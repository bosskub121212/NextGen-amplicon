// k2sub - the part of a Kraken 2 index that one set of reads needs.
//
// Kraken 2 looks minimizers up all over hash.k2d, so an index larger than the RAM is read from disk page by page:
// PlusPF (108 GB) on a 78 GB machine did 7 % of a sample in ten hours. This program works out every minimizer of the
// reads first, goes through hash.k2d once from start to end in blocks, keeps the cells those minimizers find, and
// writes them as a small index of the same format. The unchanged Kraken 2 then runs on it from RAM.
//
//   k2sub --db DIR --out DIR --mem GB --table GB --threads N reads.fq.gz [more ...]
//
// What each minimizer finds is taken from the full table with Kraken 2's own look-up (compact_hash.cc: linear probing,
// truncated keys, its false hits included), so what is in the small one is what the full one says. The one difference:
// a minimizer that is NOT in the full index can meet another one's truncated key in the small one, as it can in
// the full one, but elsewhere; the small table is kept nearly empty (1 cell in 8) so that this is ~10 times rarer than
// in the full index itself. The number expected is printed.
//
// When the distinct minimizers do not fit in --mem, the index is done in ranges: the reads are gone through once per
// range. opts.k2d is read as kraken2 2.x writes it. DNA indexes only.
//
// mmscanner.* and the k-mer / hash conventions: Kraken 2 (c) Derrick Wood, MIT, LICENSE.kraken2; kseq.h (c) Heng Li, MIT.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <fcntl.h>
#include <malloc.h>
#include <memory>
#include <mutex>
#include <string>
#include <sys/stat.h>
#include <thread>
#include <unistd.h>
#include <vector>
#include <zlib.h>
#include "mmscanner.h"
#include "kseq.h"
KSEQ_INIT(gzFile, gzread)

typedef uint64_t u64;
typedef uint32_t u32;

// _exit: other threads may still be at work on what exit() would destroy
[[noreturn]] static void die(int code, const std::string &m) { fprintf(stderr, "k2sub: %s\n", m.c_str()); fflush(stderr); _exit(code); }
static double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

static inline u64 murmur(u64 k) {
  k ^= k >> 33; k *= 0xff51afd7ed558ccdULL; k ^= k >> 33; k *= 0xc4ceb9fe1a85ec53ULL; k ^= k >> 33;
  return k;
}

struct IndexOptions {                 // kraken2_data.h, as written to opts.k2d
  size_t k, l;
  u64 spaced_seed_mask, toggle_mask;
  bool dna_db;
  u64 minimum_acceptable_hash_value;
  int revcom_version, db_version, db_type;
};

#pragma pack(push, 4)
struct Hit { u64 h; u32 v; };           // 12 bytes: there are hundreds of millions
#pragma pack(pop)

struct Header { u64 capacity, size, key_bits, value_bits; };

static const int P = 1024;            // blocks of the full table
struct Part {
  std::mutex m;
  std::vector<u64> q;                 // hashes of minimizers whose first cell is in this block
  std::vector<Hit> hit;
};
static Part part[P];
static std::atomic<int> top(P);       // blocks [low, top) are being collected
static std::atomic<long long> held(0);  // bytes in q
static long long cap_bytes;
static std::mutex shrink_m;
static Header H;
static IndexOptions O;

static void squeeze(Part &p) {        // sorted, each hash once (p.m held)
  std::sort(p.q.begin(), p.q.end());
  p.q.erase(std::unique(p.q.begin(), p.q.end()), p.q.end());
}

static void add(int b, const std::vector<u64> &v) {
  Part &p = part[b];
  std::lock_guard<std::mutex> g(p.m);
  if (b >= top.load()) return;
  if (p.q.size() + v.size() > p.q.capacity()) {
    squeeze(p);
    size_t need = p.q.size() + v.size(), want = std::max<size_t>(4 * v.size(), need + need / 2);
    if (want > p.q.capacity()) {
      std::vector<u64> n;
      n.reserve(want);
      n.insert(n.end(), p.q.begin(), p.q.end());
      held += (long long)(n.capacity() - p.q.capacity()) * 8;
      p.q.swap(n);
    }
  }
  p.q.insert(p.q.end(), v.begin(), v.end());
}

static void shrink(int low) {         // too much for --mem: the upper half of the blocks waits for a later pass
  std::lock_guard<std::mutex> g(shrink_m);
  while (held.load() > cap_bytes && top.load() - low > 1) {
    int old = top.load(), nw = low + (old - low) / 2;
    top.store(nw);
    for (int b = nw; b < old; b++) {
      std::lock_guard<std::mutex> h(part[b].m);
      held -= (long long)part[b].q.capacity() * 8;
      std::vector<u64>().swap(part[b].q);
    }
  }
}

// ── reads ──
typedef std::vector<std::string> Batch;
struct Queue {
  std::mutex m; std::condition_variable put, get;
  std::deque<std::unique_ptr<Batch>> q; int writers = 0; size_t limit = 64;
  void push(std::unique_ptr<Batch> b) {
    std::unique_lock<std::mutex> l(m);
    put.wait(l, [&] { return q.size() < limit; });
    q.push_back(std::move(b)); get.notify_one();
  }
  std::unique_ptr<Batch> pop() {
    std::unique_lock<std::mutex> l(m);
    get.wait(l, [&] { return !q.empty() || !writers; });
    if (q.empty()) return nullptr;
    auto b = std::move(q.front()); q.pop_front(); put.notify_one();
    return b;
  }
  void done() { std::lock_guard<std::mutex> l(m); writers--; get.notify_all(); }
};

static std::atomic<long long> n_reads(0), n_look(0);

static void reader(const std::string &fn, Queue &Q) {
  gzFile f = gzopen(fn.c_str(), "rb");
  if (!f) die(2, "cannot open " + fn);
  gzbuffer(f, 1 << 20);
  kseq_t *s = kseq_init(f);
  std::unique_ptr<Batch> b(new Batch);
  size_t bases = 0;
  int r;
  while ((r = kseq_read(s)) >= 0) {
    b->emplace_back(s->seq.s, s->seq.l);
    bases += s->seq.l;
    if (bases > (1 << 20)) { Q.push(std::move(b)); b.reset(new Batch); bases = 0; }
  }
  int e; gzerror(f, &e);
  if (r < -1 || (e != Z_OK && e != Z_STREAM_END)) die(2, "damaged or cut-off reads: " + fn);
  if (!b->empty()) Q.push(std::move(b));
  kseq_destroy(s); gzclose(f); Q.done();
}

static void worker(Queue &Q, int low, bool first) {
  kraken2::MinimizerScanner sc(O.k, O.l, O.spaced_seed_mask, O.dna_db, O.toggle_mask, O.revcom_version);
  std::vector<std::vector<u64>> buf(P);
  const size_t F = 1024;
  long long reads = 0, look = 0;
  while (auto b = Q.pop()) {
    for (auto &q : *b) {
      reads++;
      sc.LoadSequence(q);
      u64 last = ~0ULL, *m;
      while ((m = sc.NextMinimizer()) != nullptr) {
        if (sc.is_ambiguous() || *m == last) continue;       // classify.cc looks a run of one minimizer up once
        last = *m;
        look++;
        u64 h = murmur(*m);
        if (O.minimum_acceptable_hash_value && h < O.minimum_acceptable_hash_value) continue;
        int p = (int)((unsigned __int128)(h % H.capacity) * P / H.capacity);
        if (p < low || p >= top.load(std::memory_order_relaxed)) continue;
        auto &v = buf[p];
        v.push_back(h);
        if (v.size() == F) { add(p, v); v.clear(); if (held.load() > cap_bytes) shrink(low); }
      }
    }
  }
  for (int p = low; p < P; p++) if (!buf[p].empty()) add(p, buf[p]);
  if (first) { n_reads += reads; n_look += look; }
}

// ── the full table ──
static void read_at(int fd, char *to, u64 n, u64 off) {
  while (n) {
    ssize_t r = pread(fd, to, std::min<u64>(n, 8u << 20), off);
    if (r <= 0) die(2, "hash.k2d cannot be read to its end");
    to += r; n -= r; off += r;
  }
}

static std::atomic<long long> n_dist(0), n_hit(0);
static long long most_hits;           // half of the largest table

static void look_up(int fd, std::atomic<int> &next, int hi) {
  const u64 margin = std::min<u64>(H.capacity, 1u << 16);
  std::vector<u32> cell;
  const u32 vmask = (u32)((1ULL << H.value_bits) - 1);
  for (int b; (b = next++) < hi;) {
    Part &p = part[b];
    { std::lock_guard<std::mutex> g(p.m); squeeze(p); }
    n_dist += p.q.size();
    if (!p.q.empty()) {
      u64 a = (u64)(((unsigned __int128)b * H.capacity + P - 1) / P);
      u64 z = (u64)(((unsigned __int128)(b + 1) * H.capacity + P - 1) / P);
      u64 n = z - a + margin, in = std::min(n, H.capacity - a);
      cell.resize(n);
      read_at(fd, (char *)cell.data(), in * 4, sizeof(Header) + a * 4);
      for (u64 got = in; got < n;) {                          // probing goes on at the start of the table
        u64 m = std::min(n - got, H.capacity);
        read_at(fd, (char *)(cell.data() + got), m * 4, sizeof(Header));
        got += m;
      }
      posix_fadvise(fd, sizeof(Header) + a * 4, in * 4, POSIX_FADV_DONTNEED);
      for (u64 h : p.q) {
        u32 key = (u32)(h >> (32 + H.value_bits));
        u64 i = h % H.capacity - a, i0 = i;
        for (;; i++) {
          if (i - i0 >= H.capacity) break;
          if (i >= n) die(5, "a run of full cells longer than expected in hash.k2d");
          u32 c = cell[i];
          if (!(c & vmask)) break;
          if ((c >> H.value_bits) == key) { p.hit.push_back(Hit{h, c & vmask}); break; }
        }
      }
      p.hit.shrink_to_fit();
      if ((n_hit += p.hit.size()) > most_hits) die(4, "what the reads need does not fit in --table");
    }
    held -= (long long)p.q.capacity() * 8;
    std::vector<u64>().swap(p.q);
  }
}

template <class F> static void parallel(int t, F f) {
  std::vector<std::thread> v;
  for (int i = 0; i < t; i++) v.emplace_back(f);
  for (auto &x : v) x.join();
}

int main(int argc, char **argv) {
  mallopt(M_MMAP_THRESHOLD, 256 << 10);       // a freed list goes back to the system, not to a heap that only grows
  std::string db, out; double mem = 8, table = 8; int T = 8; std::vector<std::string> fq;
  for (int i = 1; i < argc; i++) {
    std::string a = argv[i];
    auto val = [&]() -> std::string { if (++i >= argc) die(2, a + " needs a value"); return argv[i]; };
    if (a == "--db") db = val(); else if (a == "--out") out = val(); else if (a == "--mem") mem = atof(val().c_str());
    else if (a == "--table") table = atof(val().c_str()); else if (a == "--threads") T = std::max(1, atoi(val().c_str()));
    else if (a == "--version") { puts("k2sub 1.0"); return 0; }
    else if (a[0] == '-') die(2, "unknown option " + a); else fq.push_back(a);
  }
  if (db.empty() || out.empty() || fq.empty()) die(2, "usage: k2sub --db DIR --out DIR --mem GB --table GB --threads N reads...");
  cap_bytes = (long long)(mem * 1e9);
  const long long cap0 = cap_bytes;
  most_hits = std::max<long long>((long long)(table * 1e9 / 8), 2048);

  memset(&O, 0, sizeof O);
  FILE *f = fopen((db + "/opts.k2d").c_str(), "rb");
  if (!f) die(2, "no opts.k2d in " + db);
  size_t osz = fread(&O, 1, sizeof O, f);
  fclose(f);
  if (osz < offsetof(IndexOptions, revcom_version)) die(3, "opts.k2d is of another kind");
  if (!O.dna_db) die(3, "a protein index: not supported");
  int fd = open((db + "/hash.k2d").c_str(), O_RDONLY);
  if (fd < 0) die(2, "no hash.k2d in " + db);
  read_at(fd, (char *)&H, sizeof H, 0);
  struct stat st;
  fstat(fd, &st);
  if (H.key_bits + H.value_bits != 32 || !H.capacity || (u64)st.st_size != sizeof H + 4 * H.capacity)
    die(3, "hash.k2d is not a Kraken 2 table of the usual kind (or it is cut off)");

  double t0 = now();
  int low = 0, pass = 0;
  while (low < P) {
    pass++;
    cap_bytes = std::max<long long>(cap0 - n_hit.load() * 12, cap0 / 4);
    top = P;
    Queue Q;
    Q.writers = (int)fq.size();
    std::vector<std::thread> rd;
    for (auto &x : fq) rd.emplace_back(reader, std::cref(x), std::ref(Q));
    parallel(T, [&] { worker(Q, low, pass == 1); });
    for (auto &x : rd) x.join();
    if (held.load() > cap_bytes) shrink(low);
    int hi = top.load();
    fprintf(stderr, "pass %d: minimizers of the reads for %.0f%%-%.0f%% of the index, %.0f s\n", pass,
            100.0 * low / P, 100.0 * hi / P, now() - t0);
    std::atomic<int> next(low);
    parallel(std::min(T, 12), [&] { look_up(fd, next, hi); });
    fprintf(stderr, "pass %d: %lld distinct minimizers looked up, %lld in the index, %.0f s\n", pass,
            (long long)n_dist, (long long)n_hit, now() - t0);
    low = hi;
  }
  close(fd);

  // ── the small table ──
  u64 n = n_hit, C = std::max<u64>(8 * n, 4096), most = (u64)(table * 1e9 / 4);
  C = std::min(C, std::max<u64>(most, 4096)) | 1;
  std::vector<std::atomic<u32>> t(C);
  std::atomic<long long> clash(0), used(0);
  std::atomic<int> nx(0);
  parallel(T, [&] {
    const u32 vmask = (u32)((1ULL << H.value_bits) - 1);
    long long cl = 0, us = 0;
    for (int b; (b = nx++) < P;) {
      for (auto &x : part[b].hit) {
        u32 key = (u32)(x.h >> (32 + H.value_bits)), want = (key << H.value_bits) | x.v;
        for (u64 i = x.h % C;; i = i + 1 == C ? 0 : i + 1) {
          u32 c = t[i].load(std::memory_order_relaxed);
          if (!c && t[i].compare_exchange_strong(c, want)) { us++; break; }
          if ((c >> H.value_bits) == key) { if ((c & vmask) != x.v) cl++; break; }
        }
      }
      std::vector<Hit>().swap(part[b].hit);
    }
    clash += cl; used += us;
  });
  mkdir(out.c_str(), 0755);
  std::string fn = out + "/hash.k2d", tmp = fn + ".part";
  f = fopen(tmp.c_str(), "wb");
  if (!f) die(2, "cannot write " + tmp);
  Header h2 = {C, (u64)used, H.key_bits, H.value_bits};
  bool ok = fwrite(&h2, sizeof h2, 1, f) == 1;
  for (u64 i = 0; ok && i < C; i += 1 << 22) {
    u64 m = std::min<u64>(C - i, 1 << 22);
    ok = fwrite((const char *)t.data() + i * 4, 4, m, f) == m;
  }
  if (fclose(f) || !ok) { unlink(tmp.c_str()); die(6, "the disk is full: " + tmp); }
  if (rename(tmp.c_str(), fn.c_str())) die(2, "cannot write " + fn);
  double load = (double)used / C;
  printf("{\"reads\": %lld, \"lookups\": %lld, \"distinct\": %lld, \"found\": %lld, \"passes\": %d, \"cells\": %llu, "
         "\"bytes\": %llu, \"clash\": %lld, \"chance_hits\": %.0f, \"seconds\": %.0f}\n",
         (long long)n_reads, (long long)n_look, (long long)n_dist, (long long)n_hit, pass, (unsigned long long)C,
         (unsigned long long)(C * 4 + sizeof h2), (long long)clash,
         (n_dist - n_hit) * load / (1 - load) / (double)(1ULL << H.key_bits), now() - t0);
  return 0;
}

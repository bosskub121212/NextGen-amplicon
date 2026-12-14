# คู่มือเปิดโหมด server — เครื่อง .140 (NGS2 · 192.168.1.140)

ค่าของเครื่องนี้ (ใส่ไว้ในคำสั่งทุกบรรทัดแล้ว ก๊อปไปวางได้เลย)

| รายการ | ค่า |
|---|---|
| ชื่อเล่นในหน้า login | NGS2 |
| เครื่อง | DESKTOP-ITRFMR5 · IP วงแลน 192.168.1.140 |
| WSL | `Ubuntu-D` · user `adminedge` (EDGE และ Docker อยู่ WSL ตัวอื่น ไม่ถูกแตะ) |
| โฟลเดอร์เก็บผลงาน | `D:\NGS_Data\Results` |
| พอร์ต | 8000 |

> **ก่อนเริ่ม:** เปิด Project history / Queue ดูให้แน่ใจว่า **ไม่มีงานกำลัง Running** ขั้นที่ 1, 3 และ 5 จะรีสตาร์ต backend
> และงานที่กำลังรันจะถูกตัด งานที่เสร็จแล้วไม่โดนอะไร

---

## ขั้นที่ 0 — ตรวจเครื่องก่อน (ไม่แก้อะไร) แล้วส่งผลให้ผู้ดูแลโปรแกรมดู

เครื่องนี้มี EDGE และ Docker อยู่ด้วย จึงต้องดูก่อนว่าพอร์ตและเครือข่ายไม่ชนกัน

**PowerShell (Run as Administrator):**

```powershell
Get-NetIPAddress -AddressFamily IPv4 | Where-Object IPAddress -like "192.168.*" | Select-Object IPAddress, InterfaceAlias
Get-NetConnectionProfile | Select-Object InterfaceAlias, NetworkCategory
netstat -ano | findstr ":8000"
Get-Content "$env:USERPROFILE\.wslconfig" -ErrorAction SilentlyContinue
```

**WSL (Ubuntu-D):**

```bash
ls /mnt/ && df -h /mnt/d
```

| ดูอะไร | ที่ควรเป็น | ถ้าไม่ใช่ |
|---|---|---|
| บรรทัดแรก | มี `192.168.1.140` และชื่อการ์ด เช่น `Ethernet` | ใช้ชื่อการ์ดที่เห็นในขั้นที่ 4 |
| NetworkCategory ของการ์ดนั้น | `Private` หรือ `DomainAuthenticated` | ถ้าเป็น `Public` ทำขั้นที่ 4 |
| `netstat ... :8000` | ไม่มีบรรทัดเลย หรือมีแค่ `127.0.0.1:8000` / `[::1]:8000` | มี `0.0.0.0:8000` หรือ `192.168.1.140:8000` = โปรแกรมอื่น (เช่น Docker ของ EDGE) ใช้พอร์ต 8000 อยู่ → ส่งผลมาก่อน จะเปลี่ยนไปใช้พอร์ต 8010 |
| `.wslconfig` | ไม่มีไฟล์ หรือไม่มีคำว่า `networkingMode=mirrored` | ถ้ามี mirrored → ส่งผลมาก่อน (วิธีส่งต่อพอร์ตต่างออกไป) |
| `ls /mnt/` | มี `d` | ถ้าไม่มี d → ส่งผลมาก่อน จะเลือกไดรฟ์อื่นเก็บผลงาน |

ถ้าทุกข้อตรงคอลัมน์ "ที่ควรเป็น" ทำขั้นถัดไปได้เลย

## ขั้นที่ 1 — อัปเดตโปรแกรมเป็น v2.61 (WSL Ubuntu-D)

เงื่อนไข: ที่ LA6P0RM ต้องรัน `push_github.sh` ของ v2.61.0 ผ่านแล้ว

```bash
cd ~/r16s-app
bash update.sh
pkill -f "uvicorn.*main:app"; bash start.sh
```

เปิด `http://localhost:8000` บน .140 ต้องเห็น **v2.61.0** (Settings → Updates หรือมุมขวาบน)
ปล่อยหน้าต่างนี้ไว้ (backend รันอยู่ในนั้น) แล้วเปิด WSL Ubuntu-D อีกหน้าต่างสำหรับขั้นถัดไป

## ขั้นที่ 2 — สร้างโฟลเดอร์เก็บผลงาน (WSL)

```bash
mkdir -p "/mnt/d/NGS_Data/Results"
```

## ขั้นที่ 3 — เปิดโหมด server + สร้าง admin (WSL)

```bash
cd ~/r16s-app
venv/bin/python backend/server_admin.py enable --results-root "D:\NGS_Data\Results" --nickname NGS2 --admin boss
pkill -f "uvicorn.*main:app"; bash start.sh
```

โปรแกรมจะให้ตั้งรหัสผ่านของ boss 2 รอบ ตัวอักษรจะไม่ขึ้นบนจอ เป็นเรื่องปกติ
(ใช้รหัสเดียวกับ NGS1 ก็ได้ หรือคนละรหัสก็ได้ — ผู้ใช้ของแต่ละเครื่องแยกกัน)

## ขั้นที่ 4 — เครือข่ายเป็น Private (ทำเฉพาะเมื่อขั้นที่ 0 ขึ้น Public)

PowerShell (Run as Administrator) — แทน `Ethernet` ด้วยชื่อการ์ดที่เห็นในขั้นที่ 0:

```powershell
Set-NetConnectionProfile -InterfaceAlias "Ethernet" -NetworkCategory Private
Get-NetConnectionProfile | Select-Object InterfaceAlias, NetworkCategory
```

## ขั้นที่ 5 — เปิดพอร์ตวงแลน + ให้เปิดเองตอนบูต (PowerShell แบบ Run as Administrator)

ปิด backend ในหน้าต่าง WSL ของขั้นที่ 3 ก่อน (กด `Ctrl+C`) แล้ว:

```powershell
powershell -ExecutionPolicy Bypass -File "\\wsl.localhost\Ubuntu-D\home\adminedge\r16s-app\desktop\server_setup.ps1" -Distro Ubuntu-D -LinuxUser adminedge -Port 8000
```

- จะมีหน้าต่างถาม **รหัสผ่าน Windows ของเครื่อง .140** ครั้งเดียว ใช้ให้ task เปิดโปรแกรมเองตอนบูตแม้ยังไม่มีใคร login
- จบแล้วจะแสดงที่อยู่ให้เปิดจากโน้ตบุ๊ก ต้องมี `http://192.168.1.140:8000`
  (อาจมีที่อยู่อื่นขึ้นด้วย เช่นการ์ดเสมือน ไม่ต้องสนใจ)
- สิ่งที่สคริปต์ทำบน Windows มีเท่านี้:
  - กฎ firewall ชื่อขึ้นต้นด้วย "NextGen-Amplicon" (ลบของเดิมชื่อนี้ แล้วสร้าง "NextGen-Amplicon 8000")
  - การส่งต่อพอร์ต 8000 (portproxy)
  - task "NextGen-Amplicon Server"
  - ไฟล์ `server_boot.ps1` และ `server.json` ใน `C:\ProgramData\NextGen-Amplicon\`
- ไม่แตะ WSL ตัวอื่น (EDGE, docker-desktop, Ubuntu) และไม่แก้ `.wslconfig`
- หลังจากนี้ไม่ต้องเปิด `start.sh` เองแล้ว

## ขั้นที่ 6 — เพิ่มผู้ใช้

login เป็น boss → เมนู **Admin** → **ผู้ใช้** → **+ เพิ่มผู้ใช้** (ทำให้นัก BI ทีละคน)

## ขั้นที่ 7 — ทดสอบด้วย NextGen-Amplicon.exe จากโน้ตบุ๊ก

1. ดับเบิลคลิก `NextGen-Amplicon.exe` (v2.60) → หน้า **เลือก server** → **เพิ่ม...**
   ชื่อเล่น `NGS2` · ที่อยู่ `192.168.1.140` → บันทึก (เพิ่ม `NGS1` · `192.168.1.200` ไว้ด้วยก็ได้)
2. แถว NGS2 ต้องขึ้น **● ออนไลน์** และ **v2.61.0** → **เชื่อมต่อ** → หน้า **เข้าสู่ระบบ NextGen-Amplicon — NGS2**
3. login → **ไฟล์บน server** → เปิดไดรฟ์ D → ส่งไฟล์เล็ก ๆ ขึ้นไป 1 ไฟล์ แล้ว **⬇ ดึงมาเครื่องนี้** กลับลงมา
   ต้องมีหน้าต่างถามโฟลเดอร์ในโน้ตบุ๊ก
4. เมนู **Admin** → **Log** ต้องเห็นการส่งขึ้นและดึงลงของข้อ 3
5. ตรวจว่า EDGE ยังใช้งานได้ตามปกติ
6. ถ้าสะดวก ลองรีบูต .140 โดยไม่ต้อง login แล้วเชื่อมต่อจากโน้ตบุ๊กอีกครั้ง (รอ 2–3 นาทีหลังเปิดเครื่อง)

---

## ถ้าเข้าไม่ได้

| ตรวจ | คำสั่ง (PowerShell) | ต้องได้ |
|---|---|---|
| เครือข่าย | `Get-NetConnectionProfile` | การ์ดของ 192.168.1.140 = Private |
| ส่งต่อพอร์ต | `netsh interface portproxy show v4tov4` | มีบรรทัด `192.168.1.140  8000` |
| task | `Get-ScheduledTask -TaskName "NextGen-Amplicon Server"` | State = Running |
| log | `Get-Content C:\ProgramData\NextGen-Amplicon\server_boot.log -Tail 20` | มี "forward 192.168.1.140:8000 -> …" |

ส่งผลของ 4 คำสั่งนี้มาให้ผู้ดูแลโปรแกรมดูได้เลย

## ปิดโหมด server (กลับไปเป็นเครื่องเดียวแบบเดิม)

```bash
cd ~/r16s-app
venv/bin/python backend/server_admin.py disable
pkill -f "uvicorn.*main:app"; bash start.sh
```

---

## หลังตั้งค่าเสร็จ — ใช้งานประจำ

- **ไม่ต้องรัน `start.sh` เองอีก** task "NextGen-Amplicon Server" เปิด backend ให้ตอน Windows บูต แม้ยังไม่มีใคร login
  (ถ้ารัน `start.sh` เอง มันจะปิดตัวที่ task เปิดไว้ แล้วไปรันในหน้าต่างนั้นแทน — ปิดหน้าต่างเมื่อไรโปรแกรมก็หยุด)
- **รีสตาร์ตเครื่อง:** ไม่ต้องทำอะไร รอ 2–3 นาทีหลังเปิดเครื่อง แล้วเชื่อมต่อได้เลย
- **อัปเดตโปรแกรม (v2.61 ขึ้นไป):** เมื่อมีเวอร์ชันใหม่ ปุ่ม **● อัปเดต vX** จะขึ้นที่หัวจอ — ใครที่ login อยู่ก็กดได้
  (admin ใช้ **Admin** → **อัปเดต server** ได้เหมือนเดิม) ไม่ต้องเข้ามาที่เครื่องนี้ ทุกคนที่เปิดโปรแกรมอยู่จะเห็นหน้าจอรอ 1–5 นาที แล้วกลับมาเอง (กดไม่ได้ตอนมีงาน Running)
  ถ้าปุ่มขึ้น error หรือเวอร์ชันใหม่ต้องลง tool / database เพิ่ม ให้ทำที่เครื่องแบบเดิม:
  ```bash
  bash ~/r16s-app/update.sh
  pkill -f "uvicorn.*main:app"          # task หยุดเอง
  ```
  ```powershell
  Start-ScheduledTask -TaskName "NextGen-Amplicon Server"     # PowerShell (Admin)
  ```
- **เช็กว่ารันอยู่ไหม:** `Get-ScheduledTask -TaskName "NextGen-Amplicon Server" | Select-Object TaskName, State` → `Running`
- **license:** โน้ตบุ๊กใช้ license ของ .140 — pipeline ที่ทุกคนเห็นบน NGS2 คือที่ license ของ .140 เปิดไว้

คู่มือการใช้งานประจำวันและงาน admin อยู่ใน `desktop/SERVER-TH.md`

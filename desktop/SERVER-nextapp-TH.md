# คู่มือเปิดโหมด server — เครื่อง nextapp (NGS1 · 192.168.1.200)

ค่าของเครื่องนี้ (ใส่ไว้ในคำสั่งทุกบรรทัดแล้ว ก๊อปไปวางได้เลย)

| รายการ | ค่า |
|---|---|
| ชื่อเล่นในหน้า login | NGS1 |
| IP วงแลน | 192.168.1.200 (การ์ด "Ethernet 3") |
| WSL | `Ubuntu` · user `nextapp` |
| โฟลเดอร์เก็บผลงาน | `E:\NGS_Data\Results` (ไดรฟ์ E ว่าง 285 GB; ไดรฟ์ V ไม่ใช้ เพราะ WSL มองไม่เห็น) |
| พอร์ต | 8000 |

> **ก่อนเริ่ม:** เปิด Project history / Queue ดูให้แน่ใจว่า **ไม่มีงานกำลัง Running** ขั้นที่ 1, 3 และ 5 จะรีสตาร์ต backend
> และงานที่กำลังรันจะถูกตัด งานที่เสร็จแล้วไม่โดนอะไร ส่วนงานที่รอคิวอยู่จะกลับเข้าคิวเอง

---

## ขั้นที่ 1 — อัปเดตโปรแกรมเป็น v2.57 (WSL ของ nextapp)

เงื่อนไข: ที่ LA6P0RM ต้องรัน `push_github.sh "v2.57.0: LAN server mode"` ผ่านแล้ว

```bash
cd ~/r16s-app
bash update.sh
pkill -f "uvicorn.*main:app"; bash start.sh
```

เปิด `http://localhost:8000` บน nextapp ต้องเห็น **v2.57.0** ที่มุมขวาบน ปล่อยหน้าต่าง terminal นี้ไว้ (backend รันอยู่ในนั้น) แล้วเปิด WSL อีกหน้าต่างสำหรับขั้นถัดไป

## ขั้นที่ 2 — สร้างโฟลเดอร์เก็บผลงาน (WSL)

```bash
mkdir -p "/mnt/e/NGS_Data/Results"
```

## ขั้นที่ 3 — เปิดโหมด server + สร้าง admin (WSL)

```bash
cd ~/r16s-app
venv/bin/python backend/server_admin.py enable --results-root "E:\NGS_Data\Results" --nickname NGS1 --admin boss
pkill -f "uvicorn.*main:app"; bash start.sh
```

โปรแกรมจะให้ตั้งรหัสผ่านของ boss 2 รอบ ตัวอักษรจะไม่ขึ้นบนจอ เป็นเรื่องปกติ

## ขั้นที่ 4 — เปลี่ยนเครือข่ายเป็น Private (PowerShell แบบ Run as Administrator)

ตอนนี้ "Ethernet 3" เป็น **Public** ถ้าไม่เปลี่ยน firewall จะไม่เปิดพอร์ตให้วงแลน

```powershell
Set-NetConnectionProfile -InterfaceAlias "Ethernet 3" -NetworkCategory Private
Get-NetConnectionProfile | Select-Object InterfaceAlias, NetworkCategory
```

บรรทัดที่สองต้องขึ้น `Ethernet 3   Private`

## ขั้นที่ 5 — เปิดพอร์ตวงแลน + ให้เปิดเองตอนบูต (PowerShell แบบ Run as Administrator)

```powershell
powershell -ExecutionPolicy Bypass -File "\\wsl.localhost\Ubuntu\home\nextapp\r16s-app\desktop\server_setup.ps1" -Distro Ubuntu -LinuxUser nextapp -Port 8000
```

- จะมีหน้าต่างถาม **รหัสผ่าน Windows ของเครื่อง nextapp** ครั้งเดียว ใช้ให้ task เปิดโปรแกรมเองตอนบูตแม้ยังไม่มีใคร login
- จบแล้วจะแสดงที่อยู่ให้เปิดจากโน้ตบุ๊ก เช่น `http://192.168.1.200:8000` (ถ้ามี `192.168.56.1` ขึ้นด้วย ไม่ต้องสนใจ เป็นการ์ดเครือข่ายเสมือนของ VirtualBox)
- หลังจากนี้ไม่ต้องเปิด `start.sh` เองแล้ว task จะเปิดให้ทุกครั้งที่บูต

## ขั้นที่ 6 — เพิ่มผู้ใช้

login เป็น boss → เมนู **Admin** → **ผู้ใช้** → **+ เพิ่มผู้ใช้** (ทำให้นัก BI ทีละคน)

## ขั้นที่ 7 — ทดสอบ

1. จากโน้ตบุ๊กเปิด `http://192.168.1.200:8000` → ต้องเจอ **เข้าสู่ระบบ NextGen-Amplicon — NGS1**
2. login → **ไฟล์บน server** → เปิดไดรฟ์ E → ลองส่งไฟล์เล็ก ๆ ขึ้นไป 1 ไฟล์
3. งานเก่าทั้งหมดยังอยู่ใน Project history ครบ (ไม่มีคำว่า "โดย …" เพราะรันก่อนมีระบบ login)
4. ถ้าสะดวก ลองรีบูต nextapp โดยไม่ต้อง login แล้วเปิดจากโน้ตบุ๊กอีกครั้ง ต้องเข้าได้

---

## ถ้าเข้าไม่ได้

| ตรวจ | คำสั่ง (PowerShell) | ต้องได้ |
|---|---|---|
| เครือข่าย | `Get-NetConnectionProfile` | Ethernet 3 = Private |
| ส่งต่อพอร์ต | `netsh interface portproxy show v4tov4` | มีบรรทัด `192.168.1.200  8000` |
| task | `Get-ScheduledTask -TaskName "NextGen-Amplicon Server"` | State = Running |
| log | `Get-Content C:\ProgramData\NextGen-Amplicon\server_boot.log -Tail 20` | มี "forward 192.168.1.200:8000 -> …" |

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
- **รีสตาร์ตเครื่อง:** ไม่ต้องทำอะไร รอ 2–3 นาทีหลังเปิดเครื่อง แล้วเปิด `http://192.168.1.200:8000` ได้เลย
- **อัปเดตโปรแกรม (v2.59 ขึ้นไป):** login เป็น admin จากเครื่องไหนก็ได้ → **Admin** → **อัปเดต server** → **อัปเดตและรีสตาร์ต**
  ไม่ต้องเข้ามาที่เครื่องนี้ ทุกคนที่เปิดโปรแกรมอยู่จะเห็นหน้าจอรอ 1–5 นาที แล้วกลับมาเอง (กดไม่ได้ตอนมีงาน Running)
  ถ้าปุ่มขึ้น error หรือเวอร์ชันใหม่ต้องลง tool / database เพิ่ม ให้ทำที่เครื่องแบบเดิม:
  ```bash
  bash ~/r16s-app/update.sh
  pkill -f "uvicorn.*main:app"          # task หยุดเอง
  ```
  ```powershell
  Start-ScheduledTask -TaskName "NextGen-Amplicon Server"     # PowerShell (Admin)
  ```
- **เช็กว่ารันอยู่ไหม:** `Get-ScheduledTask -TaskName "NextGen-Amplicon Server" | Select-Object TaskName, State` → `Running`
- **คำเตือน "ไม่ปลอดภัย" ใน browser** เป็นเพราะใช้ http ธรรมดาในวงแลน (ไม่มี https) — ปกติของการใช้ภายใน
- **log ขึ้น `/jobs 401` ถี่ ๆ** มาจาก NextGen-Amplicon.exe รุ่นก่อน v2.59 (ยัง login ไม่เป็น) ไม่ใช่ error — .exe v2.59 ส่ง login ไปด้วย จึงไม่ขึ้นอีกเมื่อ login ในหน้าต่างโปรแกรมแล้ว (ระหว่างยังไม่ login จะเหลือแค่ทุก 30 วินาที)

คู่มือการใช้งานประจำวันและงาน admin อยู่ใน `desktop/SERVER-TH.md`

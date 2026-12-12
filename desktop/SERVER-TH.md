# NextGen-Amplicon — คู่มือใช้เป็น server ในวงแลน (v2.57)

ให้ทีมใช้โปรแกรมบนเครื่องแรง (เช่น .200, .140) จากโน้ตบุ๊กของตัวเองผ่าน browser โดยไม่ต้อง Remote Desktop
แต่ละคน login ด้วยชื่อของตัวเอง ส่งไฟล์ขึ้น–ลงผ่านโปรแกรม และทุกการส่งเข้า–ออกถูกบันทึกไว้

---

## ส่วนที่ 1 — ตั้งค่าเครื่อง server (ทำครั้งเดียว โดย admin)

### ค่าของแต่ละเครื่อง

| เครื่อง | IP | WSL (distro) | user ใน Linux |
|---|---|---|---|
| NGS2 | 192.168.1.140 | `Ubuntu-D` | `adminedge` |
| NGS1 (nextapp) | 192.168.1.200 | ดูด้วย `wsl -l -v` | ดูด้วย `whoami` ใน WSL |

ใช้ค่าในตารางแทนตัวอย่างในคำสั่งด้านล่าง

### ขั้นที่ 1 — อัปเดตโปรแกรมเป็น v2.57 ขึ้นไป (ใน WSL ของเครื่อง server)

```bash
cd ~/r16s-app
bash update.sh
bash start_backend.sh
```

เปิด `http://localhost:8000` บนเครื่อง server แล้วดูมุมขวาบน ต้องขึ้น v2.57.0 ขึ้นไป

### ขั้นที่ 2 — เปิดโหมด server และสร้าง admin (ใน WSL)

```bash
cd ~/r16s-app
venv/bin/python backend/server_admin.py enable --results-root "D:\NGS_Data\Results" --nickname NGS2 --admin boss
bash start_backend.sh
```

- `--results-root`: โฟลเดอร์บน Windows ที่ใช้เก็บผลงานตอนกด "ออก Result" หรือ "ออก Report"
  ผลของแต่ละงานจะอยู่ใน `<โฟลเดอร์นี้>\<ชื่องาน>` ไดรฟ์ต้องมีอยู่จริง ส่วนตัวโฟลเดอร์ โปรแกรมจะสร้างให้เอง
- `--nickname`: ชื่อเล่นของเครื่อง ขึ้นในหน้า login และหัวหน้าจอ
- `--admin boss`: สร้างผู้ใช้ admin ชื่อ boss โปรแกรมจะให้ตั้งรหัสผ่าน 2 รอบ
- ต้องรีสตาร์ต backend ทุกครั้งหลังเปิดหรือปิดโหมด server

### ขั้นที่ 3 — เปิดพอร์ตให้วงแลน และให้โปรแกรมเปิดเองตอนบูต (PowerShell บน Windows)

เปิด PowerShell แบบ **Run as Administrator** (คลิกขวาที่ PowerShell แล้วเลือก Run as administrator):

```powershell
powershell -ExecutionPolicy Bypass -File "\\wsl.localhost\Ubuntu-D\home\adminedge\r16s-app\desktop\server_setup.ps1" -Distro Ubuntu-D -LinuxUser adminedge -Port 8000
```

สคริปต์ server_setup.ps1 จะทำ 5 อย่าง:
1. ตรวจว่ามี WSL ชื่อนั้นและมีโปรแกรมอยู่ข้างใน
2. เปิด Windows Firewall ให้พอร์ต 8000 เฉพาะเครือข่าย **Domain / Private** ไม่เปิดให้เครือข่าย Public
3. **ถามรหัสผ่าน Windows ของเครื่องนี้ครั้งเดียว** แล้วเก็บไว้ใน Task Scheduler เพื่อให้เปิดโปรแกรมเองตอนบูตได้แม้ยังไม่มีใคร login
4. สร้าง task ชื่อ **"NextGen-Amplicon Server"** ทุกครั้งที่บูต task นี้จะเปิด backend และส่งต่อพอร์ตจาก IP วงแลนเข้า WSL
5. เริ่ม task ทันที แล้วแสดงที่อยู่ที่ใช้เปิดจากโน้ตบุ๊ก

สคริปต์นี้ไม่แตะ WSL ตัวอื่น (EDGE, Docker) และไม่แก้การตั้งค่าของ WSL

> ถ้าเครือข่ายของเครื่องเป็น **Public** firewall จะไม่เปิดให้ ดูได้ด้วย `Get-NetConnectionProfile`
> ถ้าเป็นวง LAN ของบริษัท เปลี่ยนเป็น Private ได้ด้วย:
> `Set-NetConnectionProfile -InterfaceAlias "Ethernet" -NetworkCategory Private`

### ขั้นที่ 4 — เพิ่มผู้ใช้

เลือกได้ 2 วิธี:

- **จากโปรแกรม (แนะนำ):** login เป็น admin แล้วไปที่เมนู **Admin** → แท็บ **ผู้ใช้** → **+ เพิ่มผู้ใช้**
- **จาก WSL:**
  ```bash
  venv/bin/python backend/server_admin.py adduser bi1          # ผู้ใช้ทั่วไป
  venv/bin/python backend/server_admin.py adduser bi2 --admin  # admin อีกคน
  ```

ชื่อผู้ใช้ใช้ได้ a–z, 0–9, `_ . -` ยาว 2–32 ตัว

### ขั้นที่ 5 — ทดสอบจากโน้ตบุ๊ก

1. เปิด Edge หรือ Chrome ไปที่ `http://192.168.1.140:8000`
2. ต้องเจอหน้า **เข้าสู่ระบบ NextGen-Amplicon — NGS2** ให้ login ด้วยผู้ใช้ที่สร้างไว้
3. ไปที่เมนู **ไฟล์บน server** แล้วลองส่งไฟล์เล็ก ๆ ขึ้นไป 1 ไฟล์
4. รีบูตเครื่อง server ทิ้งไว้โดยไม่ต้อง login แล้วลองเปิดจากโน้ตบุ๊กอีกครั้ง ต้องเข้าได้

---

## ส่วนที่ 2 — ใช้งานประจำวัน (นัก BI)

| อยากทำ | ทำที่ไหน |
|---|---|
| ส่งข้อมูลดิบขึ้น server | **ไฟล์บน server** → เปิดโฟลเดอร์ปลายทาง → **⬆ ส่งไฟล์จาก NB** / **⬆ ส่งทั้งโฟลเดอร์** หรือลากไฟล์มาวางในรายการ |
| สร้างโฟลเดอร์ | **+ โฟลเดอร์ใหม่** |
| เริ่มงานจากโฟลเดอร์บน server | ติ๊กโฟลเดอร์ → **▶ ใช้เป็น input** → เลือก pipeline → ฟอร์มกรอก path ให้แล้ว กด "Use this folder" / "ใช้โฟลเดอร์บน server" |
| รันเสร็จ | ป๊อปอัป **✅ งาน … รันเสร็จ** → **ออก Result** / **ออก Report** → **📁 เปิดโฟลเดอร์** |
| ดึงผลลงโน้ตบุ๊ก | ติ๊กไฟล์หรือโฟลเดอร์ → **⬇ ดึงมา NB** → **แยกไฟล์** หรือ **รวมเป็น zip** (ไฟล์ลงโฟลเดอร์ Downloads) |
| ลบไฟล์ | ติ๊ก → **🗑 ลบ** → ยืนยัน 2 ครั้ง → ไฟล์ย้ายไปถังขยะ 15 วัน |
| เอาไฟล์ที่เพิ่งลบคืน | **ไฟล์บน server** → **รายการรอลบของฉัน** → **ยกเลิกการลบ** (ภายใน 15 วัน) |

**ข้อควรรู้**

- **ส่งไฟล์ใหญ่แล้วเน็ตสะดุด:** โปรแกรมจะส่งต่อจากจุดเดิมเอง ถ้าขึ้น ✗ ให้กด **ส่งต่อ** ระหว่างส่งอย่าปิดหน้าเว็บ
- **ชื่อไฟล์ชนกับไฟล์บน server:**
  - ขนาดเท่ากัน: โปรแกรมข้ามให้
  - ขนาดต่างกัน: โปรแกรมถามว่าจะข้าม เก็บทั้งคู่ หรือแทนที่ ถ้าแทนที่ ไฟล์เดิมจะเข้าถังขยะ 15 วัน
- **โฟลเดอร์ที่งานกำลังรันใช้อยู่:** ลบหรือเปลี่ยนชื่อไม่ได้จนกว่างานจะจบ
- **ทุกคนเห็นงานของทุกคน:** แต่ละงานมีคำว่า "โดย <ชื่อ>" บอกคนสั่ง
- **หมดเวลาเข้าสู่ระบบ** หลังไม่ได้ใช้งาน 12 ชั่วโมง login ใหม่แล้วงานส่งไฟล์ที่ค้างจะทำต่อเอง

---

## ส่วนที่ 3 — งาน admin

เมนู **Admin** (เห็นเฉพาะ admin):

- **ผู้ใช้:** เพิ่มผู้ใช้ รีเซ็ตรหัสผ่าน (ผู้ใช้คนนั้นจะถูกออกจากระบบทุกเครื่อง) และลบผู้ใช้
- **Log:** ใคร ทำอะไร เมื่อไหร่ ไฟล์ไหน ขนาดเท่าไร กรองตามผู้ใช้ การกระทำ วันที่ หรือชื่อไฟล์ได้ และกด **Export Excel** ได้
- **รอลบ:** รายการที่ผู้ใช้ขอลบ (รออนุมัติ N รายการ, X GB) กด **กู้คืน** หรือ **ลบทันที** ได้ ถ้าไม่มีใครกด ระบบจะลบถาวรเองเมื่อครบ 15 วัน
- **ตั้งค่า server:** ชื่อเล่น โฟลเดอร์รวมผลงาน และพอร์ต ถ้าเปลี่ยนพอร์ต ต้องรันขั้นที่ 3 ใหม่ด้วยพอร์ตใหม่ แล้วรีสตาร์ต backend

admin ลบไฟล์จากหน้า **ไฟล์บน server** แล้วไฟล์จะหายถาวรทันทีหลังยืนยัน 2 ครั้ง ไม่ผ่านถังขยะ

**ลืมรหัสผ่าน admin** (ใน WSL ของเครื่อง server):
```bash
cd ~/r16s-app && venv/bin/python backend/server_admin.py passwd boss
```

---

## ส่วนที่ 4 — แก้ปัญหา

| อาการ | ตรวจ / แก้ |
|---|---|
| โน้ตบุ๊กเปิด `http://IP:8000` ไม่ได้ | 1) บนเครื่อง server เปิด `http://localhost:8000` ได้ไหม ถ้าไม่ได้แปลว่า backend ไม่ทำงาน ดูแถวถัดไป<br>2) PowerShell: `netsh interface portproxy show v4tov4` ต้องมีบรรทัดของ IP วงแลนกับพอร์ต 8000<br>3) `Get-NetConnectionProfile` ต้องเป็น Private หรือ Domain<br>4) ดู log `C:\ProgramData\NextGen-Amplicon\server_boot.log` |
| หลังรีบูต backend ไม่ขึ้น | Task Scheduler → **NextGen-Amplicon Server** → ดู Last Run Result หรือสั่ง `Start-ScheduledTask -TaskName "NextGen-Amplicon Server"` แล้วดู `server_boot.log` ถ้าเพิ่งเปลี่ยนรหัสผ่าน Windows ให้รันขั้นที่ 3 ใหม่ |
| IP ของเครื่อง server เปลี่ยน | รีบูต 1 ครั้ง task จะตั้งค่าส่งต่อพอร์ตให้ใหม่ (แนะนำตั้ง IP ของ server ให้คงที่) |
| login ไม่ได้ | ให้ admin รีเซ็ตรหัสผ่านในหน้า Admin หรือใช้คำสั่ง `server_admin.py passwd <ชื่อ>` |
| ออก Result แล้วขึ้น "ยังไม่ได้ตั้งโฟลเดอร์ผลงาน" | Admin → ตั้งค่า server → ใส่ results root แล้วกดบันทึก |
| กล่องความคืบหน้างานของ .exe บนเครื่อง server ว่าง | ปกติในเวอร์ชันนี้ (.exe ยัง login ไม่เป็น) ดูความคืบหน้าในหน้า Project history แทน จะแก้ในเวอร์ชันถัดไป |
| ช่อง IP ใน Log เป็น IP ของตัว server เอง | ปกติ เพราะการส่งต่อพอร์ตของ Windows ทำให้ IP เป็นแบบนี้ ให้ดูจากชื่อผู้ใช้แทน |

---

## ส่วนที่ 5 — ปิดโหมด server

1. ใน WSL ปิดโหมดแล้วรีสตาร์ต backend เครื่องจะกลับไปใช้แบบเครื่องเดียว ไม่ต้อง login และหน้า server ทั้งหมดหายไป
   ```bash
   cd ~/r16s-app
   venv/bin/python backend/server_admin.py disable
   bash start_backend.sh
   ```
2. (ไม่บังคับ) ถอนการตั้งค่า Windows ใน PowerShell แบบ Run as Administrator
   ```powershell
   Unregister-ScheduledTask -TaskName "NextGen-Amplicon Server" -Confirm:$false
   Get-NetFirewallRule -DisplayName "NextGen-Amplicon *" | Remove-NetFirewallRule
   netsh interface portproxy show v4tov4      # ดู IP ที่ตั้งไว้
   netsh interface portproxy delete v4tov4 listenport=8000 listenaddress=192.168.1.140
   ```

ผู้ใช้ log และถังขยะยังเก็บอยู่ที่ `~/r16s-app/backend/server/` ถ้าเปิดโหมด server ใหม่ ข้อมูลเหล่านี้จะกลับมาใช้ได้ทันที

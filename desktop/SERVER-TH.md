# NextGen-Amplicon — ใช้เป็น server ในวงแลน (v2.57)

ให้คนในทีมใช้โปรแกรมบนเครื่องนี้จากโน้ตบุ๊กของตัวเองผ่าน browser โดยไม่ต้องรีโมท แต่ละคน login ด้วยชื่อของตัวเอง

1. **เปิดโหมด server และสร้าง admin** (ใน WSL ของเครื่อง server):
   ```bash
   cd ~/r16s-app
   venv/bin/python backend/server_admin.py enable --results-root "D:\NGS_Data\Results" --nickname NGS2 --admin boss
   bash start_backend.sh          # รีสตาร์ต backend
   ```
   เพิ่มผู้ใช้ได้ทั้งในหน้า Admin ของโปรแกรม หรือ `venv/bin/python backend/server_admin.py adduser bi1`
2. **เปิดพอร์ตให้วงแลน + ให้ backend เปิดเองตอนบูต** — PowerShell แบบ **Run as Administrator** บน Windows ของเครื่อง server:
   ```powershell
   powershell -ExecutionPolicy Bypass -File "\\wsl.localhost\Ubuntu-D\home\adminedge\r16s-app\desktop\server_setup.ps1" -Distro Ubuntu-D -LinuxUser adminedge -Port 8000
   ```
   สคริปต์จะถามรหัสผ่าน Windows ครั้งเดียว (เก็บไว้ใน Task Scheduler) เปิด firewall เฉพาะเครือข่าย Domain/Private
   และไม่แตะ WSL ตัวอื่น (EDGE / Docker)
3. **จากโน้ตบุ๊ก** เปิด `http://192.168.1.140:8000` (IP ของเครื่อง server) แล้ว login

ปิดโหมด server: `venv/bin/python backend/server_admin.py disable` แล้วรีสตาร์ต backend

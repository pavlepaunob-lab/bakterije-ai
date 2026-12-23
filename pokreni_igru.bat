@echo off
rem Pokrece lokalnu stranicu za igranje sa modelom i otvara je u pregledacu.
cd /d "%~dp0model_bakterije"
"%~dp0.venv\Scripts\python.exe" -I -X utf8 igraj.py
pause

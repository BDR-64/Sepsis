#!/usr/bin/env python3
"""check_page_parity.py — PDF ve DOCX sayfa sayılarının eşit olduğunu denetler.

Neden: iki çıktı farklı motorlarla üretiliyor (Chrome / Word) ve 22 Kasım 2026'da
abstract kısaltıldığında PDF 44'ten düşerken Word 45'te kalmıştı. Her yeniden
üretimden sonra iki sayının eşit olduğunu elle kontrol etmek yerine bu script
ölçüp karşılaştırır.

Ölçüm:
  * PDF  — sayfa ağacındaki /Type /Page nesneleri doğrudan baytlardan sayılır;
           harici araç, ağ veya kütüphane gerekmez.
  * DOCX — bir yerleşim motoru taşımadığı için sayfa sayısı Microsoft Word'ün
           kendi dizgisinden alınır (AppleScript `compute statistics`). Belge,
           açık bir Word oturumunda açılıp kaydedilmeden kapatılır; script
           Word'ü yalnız kendisi başlattıysa ve açık belge kalmadıysa kapatır.

Önbellek: ölçüm, DOCX'in SHA-256'sı ve Word sürümüyle birlikte yazılır; ikisi de
değişmedikçe belge yeniden dizgilmez (--refresh atlar). Sürüm, Word açılmadan
uygulama paketinin Info.plist'inden okunur; paket bulunamazsa önbellek hiç
kullanılmaz ve her koşu yeniden ölçer.

Kullanım:
  python pipeline/check_page_parity.py [--refresh] [pdf] [docx]
Varsayılanlar: submission/AG-SEPSIS_Manuscript.pdf ve .../AG-SEPSIS_Manuscript.docx
Çıkış kodları: 0 eşit, 1 farklı, 2 sayfa sayısı ölçülemedi.
"""

import hashlib
import json
import os
import plistlib
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = None
for up in (os.path.dirname(HERE), os.path.dirname(os.path.dirname(HERE))):
    for cand in (up, os.path.join(up, "submission")):
        if os.path.isfile(os.path.join(cand, "AG-SEPSIS_Manuscript.pdf")):
            PKG = cand
            break
    if PKG:
        break
if PKG is None:
    PKG = os.path.join(os.path.dirname(HERE), "submission")

args = [a for a in sys.argv[1:] if not a.startswith("--")]
PDF = args[0] if len(args) > 0 else os.path.join(PKG, "AG-SEPSIS_Manuscript.pdf")
DOCX = args[1] if len(args) > 1 else os.path.join(PKG, "AG-SEPSIS_Manuscript.docx")
CACHE = os.path.join(os.path.dirname(os.path.abspath(DOCX)), ".page_parity_cache.json")

WORD_APPS = ("/Applications/Microsoft Word.app",
             os.path.expanduser("~/Applications/Microsoft Word.app"))


def pdf_pages(path):
    """Count /Type /Page objects (not the /Pages tree nodes)."""
    with open(path, "rb") as f:
        return len(re.findall(rb"/Type\s*/Page(?![s\w])", f.read()))


def word_version():
    """Sürümü paketten oku (Word açılmaz); bilinmiyorsa boş dize."""
    for app in WORD_APPS:
        try:
            with open(os.path.join(app, "Contents", "Info.plist"), "rb") as f:
                return plistlib.load(f).get("CFBundleShortVersionString", "")
        except (OSError, plistlib.InvalidFileException):
            pass
    return ""


def osascript(script):
    return subprocess.run(["osascript", "-e", script], capture_output=True,
                          text=True, timeout=30)


def word_running():
    return subprocess.run(["pgrep", "-x", "Microsoft Word"],
                          stdout=subprocess.DEVNULL).returncode == 0


def document_names():
    """Açık belgelerin adları; Word yanıt vermezse None."""
    r = osascript('tell application "Microsoft Word" to return '
                  '(name of every document)')
    if r.returncode != 0:
        return None
    out = (r.stdout or "").strip()
    return [n.strip() for n in out.split(",")] if out else []


# Tek AppleScript çağrısı: belgeyi aç, aktif belgenin bizim dosyamız olduğunu
# doğrula, sayfaları oku ve o belgeyi kaydetmeden kapat. Ad doğrulaması, open
# başarısız olursa kullanıcının açık belgesinin kapatılmasını engeller.
MEASURE = '''on run argv
    set p to item 1 of argv
    set nm to item 2 of argv
    set n to 0
    tell application "Microsoft Word"
        open POSIX file p
        set d to active document
        if name of d is not nm then error "beklenmeyen belge: " & (name of d)
        repeat 40 times
            try
                set n to (compute statistics of d statistic statistic pages)
            end try
            if n > 0 then exit repeat
            delay 3
        end repeat
        close d saving no
    end tell
    return n
end run'''


def close_document(name):
    osascript('tell application "Microsoft Word" to close document "%s" '
              'saving no' % name.replace('"', '\\"'))


def word_pages(path):
    """Measure the DOCX in Word; leave Word exactly as it was found."""
    name = os.path.basename(path)
    started_by_us = not word_running()
    before = document_names() or []
    try:
        r = subprocess.run(["osascript", "-e", MEASURE, os.path.abspath(path), name],
                           capture_output=True, text=True, timeout=180)
        out = (r.stdout or "").strip()
        if r.returncode == 0 and out.isdigit() and int(out) > 0:
            return int(out)
        raise RuntimeError((r.stderr or out).strip() or "Word yanıt vermedi")
    finally:
        # yalnız bizim açtığımız belge (zaten açıksa kullanıcınınki kapatılmaz)
        if name not in before:
            close_document(name)
        # yalnız bizim başlattığımız oturum, yalnız açık belge kalmadıysa
        if started_by_us and word_running() and document_names() == []:
            osascript('tell application "Microsoft Word" to quit saving no')


def docx_pages(path):
    with open(path, "rb") as f:
        digest = hashlib.sha256(f.read()).hexdigest()
    version = word_version()
    if version and "--refresh" not in sys.argv[1:]:
        try:
            with open(CACHE, encoding="utf-8") as f:
                cache = json.load(f)
            if (cache.get("docx_sha256") == digest
                    and cache.get("word_version") == version
                    and cache.get("pages", 0) > 1):
                return cache["pages"], "cache"
        except (OSError, ValueError):
            pass
    pages = word_pages(path)
    try:
        with open(CACHE, "w", encoding="utf-8") as f:
            json.dump({"docx_sha256": digest, "word_version": version,
                       "pages": pages}, f, indent=1)
    except OSError:
        pass
    return pages, "Word"


try:
    pdf_n = pdf_pages(PDF)
except OSError as e:
    print("PDF okunamadı:", e)
    sys.exit(2)
try:
    docx_n, source = docx_pages(DOCX)
except (OSError, subprocess.SubprocessError, RuntimeError) as e:
    print("PDF: %d sayfa" % pdf_n)
    print("DOCX sayfa sayısı ölçülemedi (%s)." % e)
    print("Word kurulu değilse sayfa eşitliği yalnız elle doğrulanabilir.")
    sys.exit(2)

print("PDF : %d sayfa" % pdf_n)
print("DOCX: %d sayfa  (%s)" % (docx_n, source))
if pdf_n != docx_n:
    print("!! PARİTE BOZULDU: PDF %d, DOCX %d (fark %+d)"
          % (pdf_n, docx_n, docx_n - pdf_n))
    sys.exit(1)
print("OK: sayfa sayıları eşit (%d/%d)" % (pdf_n, docx_n))

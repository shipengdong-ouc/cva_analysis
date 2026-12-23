import csv
import platform
import sys
from importlib.metadata import version

with open(sys.argv[1], "w", newline="") as out:
    rows = csv.writer(out)
    rows.writerow(["package", "version"])
    rows.writerow(["Python", platform.python_version()])
    for name in ("numpy", "Pillow", "pdfplumber", "pypdf", "pypdfium2", "reportlab"):
        rows.writerow([name, version(name)])

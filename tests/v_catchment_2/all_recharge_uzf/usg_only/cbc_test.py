import os
import re

cbc_path = os.path.join("output-test", "vcatch2.cbc")

print("Exists:", os.path.isfile(cbc_path))
if os.path.isfile(cbc_path):
    print("Size (bytes):", os.path.getsize(cbc_path))

with open(cbc_path, "rb") as f:
    data = f.read(4096)

print("\nFirst 256 raw bytes:")
print(repr(data[:256]))

print("\nPrintable ASCII strings found in first 4096 bytes:")
strings = re.findall(rb"[ -~]{4,}", data)
for s in strings:
    try:
        print(s.decode("ascii", errors="ignore"))
    except Exception:
        pass
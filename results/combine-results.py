import re
import shutil
from pathlib import Path

directory = Path(".")
output = directory / ".." /"results.log"

pattern = re.compile(r"N(\d+)_[TP](\d+)\.log")

files = []

for file in directory.glob("*.log"):
    match = pattern.fullmatch(file.name)

    if match and file.is_file():
        n, tp = map(int, match.groups())
        files.append((n, tp, file))

files.sort(key=lambda x: (x[0], x[1]))

with output.open("ab") as out:
    for _, _, file in files:
        out.write(f"{file.name}:\n".encode())

        with file.open("rb") as src:
            shutil.copyfileobj(src, out)

        out.write(b"\n\n")

"""Correct the text layer of the two MATLAB vector plots used in the paper.

Only the specific one-symbol font subsets produced by the archived MATLAB
export are eligible. If a different font layout is found, leave it alone.
"""
from io import BytesIO
from pathlib import Path
import re

from pypdf import PdfReader, PdfWriter


FIGURES = Path(__file__).resolve().parent.parent / "figures"
LABELS = {
    "profiles.pdf": {"mwb_cmmi10": (";", "ρ")},
    "spacing.pdf": {"mwb_cmmi10": ("2", "η"), "mwb_cmsy10": ("$", "∗")},
}


def fix(path, labels):
    source = PdfReader(BytesIO(path.read_bytes()))
    writer = PdfWriter(clone_from=source)
    changed = False
    for ref in writer.pages[0]["/Resources"].get("/Font", {}).values():
        font = ref.get_object()
        family = str(font.get("/BaseFont", "")).split("+")[-1]
        if family not in labels or "/ToUnicode" not in font:
            continue
        old, new = labels[family]
        cmap = font["/ToUnicode"]
        original = cmap.get_data()
        # Require exactly the original two entries, including the null glyph.
        entries = re.findall(rb"beginbfchar(.*?)endbfchar", original, re.S)
        expected = f"<0000><ffff><0001><{ord(old):04x}>".encode()
        if len(entries) != 1 or b"".join(entries[0].lower().split()) != expected:
            continue
        replacement = f"<0001> <{ord(new):04X}>".encode()
        cmap.set_data(re.sub(rb"<0001>\s*<....>", replacement, original))
        changed = True

    if changed:
        output = BytesIO()
        writer.write(output)
        result = PdfReader(output).pages[0].extract_text()
        if not all(symbol in result for _, symbol in labels.values()):
            raise ValueError(f"Unexpected axis labels in {path.name}")
        path.write_bytes(output.getvalue())
    print(path.name, "updated" if changed else "unchanged")


if __name__ == "__main__":
    for name, mapping in LABELS.items():
        fix(FIGURES / name, mapping)

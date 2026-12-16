"""Embed previously verified Lean and its log in the complete Russian report."""
import hashlib
import pathlib
import re
import zipfile

root = pathlib.Path(__file__).resolve().parents[2]
folder = root / "outputs" / "lean-fpt"
report = folder / "final-proof.ru.md"
source_bytes = (folder / "FirstPassageGompertz.lean").read_bytes()
source = source_bytes.decode("utf-8")
log = (folder / "verification.log").read_text(encoding="utf-8")
digest = hashlib.sha256(source_bytes).hexdigest()
assert digest == "7a902ee595c92b97e2f52ae44edcd4f14b03f62f60b1d823430d59eedffa7f21"
assert digest in log
assert re.findall(r"EXIT CODE: (\d+)", log) == ["0", "0", "0"]
assert "Build completed successfully (3167 jobs)." in log
assert "sorryAx" not in log
assert not re.search(r"\b(sorry|admit|axiom)\b", source)

text = report.read_text(encoding="utf-8")
if "<!-- VERIFIED_LEAN_SOURCE -->" in text:
    text = text.replace("<!-- VERIFIED_LEAN_SOURCE -->", "```lean\n" + source + "```\n")
if "<!-- VERIFICATION_LOG -->" in text:
    text = text.replace("<!-- VERIFICATION_LOG -->", "```text\n" + log + "```\n")
report.write_text(text, encoding="utf-8", newline="\n")

embedded = text.split("```lean\n", 1)[1].split("```", 1)[0]
assert embedded.replace("\r\n", "\n") == source.replace("\r\n", "\n")
assert text.count("```") % 2 == 0
assert "<!-- VERIFIED_LEAN_SOURCE -->" not in text
assert "<!-- VERIFICATION_LOG -->" not in text
assert "\ufffd" not in text
assert text.count(r"\[") == text.count(r"\]")
assert text.count(r"\(") == text.count(r"\)")
assert "Приложение А" in text and "Приложение Б" in text

archive = root / "outputs" / "first-passage-gompertz.zip"
with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as bundle:
    for path in sorted(folder.iterdir()):
        if path.is_file():
            bundle.write(path, "lean-fpt/" + path.name)

with zipfile.ZipFile(archive) as bundle:
    assert bundle.testzip() is None
    assert bundle.read("lean-fpt/final-proof.ru.md") == report.read_bytes()
    assert bundle.read("lean-fpt/FirstPassageGompertz.lean") == source_bytes

print("Complete report:", report)
print("Report bytes:", report.stat().st_size)
print("Report lines:", len(text.splitlines()))
print("Embedded Lean lines:", len(source.splitlines()))
print("Verified Lean SHA256:", digest)
print("Archive bytes:", archive.stat().st_size)
print("REPORT AND ARCHIVE CHECKS PASSED")

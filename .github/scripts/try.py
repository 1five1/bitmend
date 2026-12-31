import pathlib
import subprocess
import sys
import tempfile

program = str(pathlib.Path(sys.argv[1]).resolve())
if sys.platform != "win32":
    pathlib.Path(program).chmod(0o755)
pictures = pathlib.Path("images")
with tempfile.TemporaryDirectory() as folder:
    folder = pathlib.Path(folder)
    for name in ("examples.png",):
        original = (pictures / name).read_bytes()
        for share in (0.2, 0.5, 0.8):
            damaged = bytearray(original)
            damaged[int(len(damaged) * share)] ^= 16
            source, fixed = folder / "damaged picture.png", folder / "fixed picture.png"
            source.write_bytes(damaged)
            subprocess.run([program, "repair", str(source), "-o", str(fixed)], check=True)
            if fixed.read_bytes() != original or source.read_bytes() != damaged:
                sys.exit(f"{name} was not restored at {share}")
        healthy = subprocess.run([program, "check", str(pictures / name)])
        if healthy.returncode:
            sys.exit(f"{name} is healthy but was reported as damaged")
    jpeg = pictures / "example.jpg"
    original = jpeg.read_bytes()
    damaged = bytearray(original)
    damaged[int(len(damaged) * 0.15)] ^= 1
    source, fixed = folder / "damaged.jpg", folder / "fixed.jpg"
    source.write_bytes(damaged)
    subprocess.run([program, "repair", str(source), "-o", str(fixed)])
    if fixed.read_bytes() != original:
        sys.exit("the JPEG was not restored")
print("every picture was restored byte for byte")

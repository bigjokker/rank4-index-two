"""Run the self-contained arithmetic checks in a temporary directory."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def check_identities(package):
    result = {}
    with tempfile.TemporaryDirectory(prefix="rk4-identities-") as directory:
        dest = Path(directory)
        for name, data in (("identity105.py","CHECK_105.json"), ("identity_cs.py","CHECK_CS.json")):
            source = package / "families"
            script = dest / name
            shutil.copyfile(source / name, script)
            subprocess.run([sys.executable, "-I", "-B", str(script)], cwd=dest, check=True)
            got = json.loads((dest / data).read_bytes())
            assert got == json.loads((source / data).read_bytes())
            if name=="identity105.py":
                result["matched_ball"] = got["ball_including_zero"]
                result["deep_examples"] = len(got["deep"])
            else:
                result["cs_member_residues"] = got["sizes"][:2]
    return result

"""git_stamp'in commitlenmemiş kodu yakaladığını sınar (denetim bulgusu H4).

Kırmızı->yeşil kanıtı: `-untracked` son eki olmadan, HEAD'de HİÇ BULUNMAYAN bir betiğin ürettiği
sonuç temiz commit'le damgalanıyordu. `test_untracked_py_is_flagged` düzeltmeden önce KALIR.

Çalıştırma: python -m pytest tests/ -q   (ya da: python tests/test_git_stamp.py)
"""
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "kill_tests"))
import _common as C  # noqa: E402


def _git(d, *args):
    subprocess.run(["git", "-c", "user.email=t@t", "-c", "user.name=t", *args],
                   cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def _repo(d):
    _git(d, "init", "-q")
    with open(os.path.join(d, "a.py"), "w") as fh:
        fh.write("x = 1\n")
    _git(d, "add", "a.py")
    _git(d, "commit", "-q", "-m", "ilk")


def test_clean_repo_has_no_suffix():
    with tempfile.TemporaryDirectory() as d:
        _repo(d)
        st = C.git_stamp(d)
        assert "-dirty" not in st and "-untracked" not in st, st


def test_modified_tracked_py_is_flagged():
    with tempfile.TemporaryDirectory() as d:
        _repo(d)
        with open(os.path.join(d, "a.py"), "a") as fh:
            fh.write("y = 2\n")
        assert C.git_stamp(d).endswith("-dirty"), C.git_stamp(d)


def test_untracked_py_is_flagged():
    """KIRMIZI testi: düzeltmeden önce bu kalır — git diff yeni dosyayı görmez."""
    with tempfile.TemporaryDirectory() as d:
        _repo(d)
        with open(os.path.join(d, "yeni_betik.py"), "w") as fh:
            fh.write("z = 3\n")
        st = C.git_stamp(d)
        assert st.endswith("-untracked"), f"izlenmeyen .py yakalanmadı: {st}"


def test_both_flags():
    with tempfile.TemporaryDirectory() as d:
        _repo(d)
        with open(os.path.join(d, "a.py"), "a") as fh:
            fh.write("y = 2\n")
        with open(os.path.join(d, "yeni_betik.py"), "w") as fh:
            fh.write("z = 3\n")
        assert C.git_stamp(d).endswith("-dirty-untracked"), C.git_stamp(d)


def test_gitignored_py_is_not_flagged():
    """.gitignore'daki .py bilerek dışarıda: damgayı kirletmemeli."""
    with tempfile.TemporaryDirectory() as d:
        _repo(d)
        with open(os.path.join(d, ".gitignore"), "w") as fh:
            fh.write("gecici.py\n")
        _git(d, "add", ".gitignore")
        _git(d, "commit", "-q", "-m", "ignore")
        with open(os.path.join(d, "gecici.py"), "w") as fh:
            fh.write("z = 3\n")
        st = C.git_stamp(d)
        assert "-untracked" not in st, st


if __name__ == "__main__":
    for n, f in sorted(globals().items()):
        if n.startswith("test_") and callable(f):
            f()
            print(f"  {n}: GEÇTİ")
    print("hepsi geçti")

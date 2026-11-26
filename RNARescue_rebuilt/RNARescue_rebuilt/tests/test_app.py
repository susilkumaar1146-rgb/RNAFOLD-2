import ast
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PAGES = ["views/home.py", "views/folding.py", "views/mutation_rescue.py", "views/durability_results.py"]


def test_page_files_exist_and_compile():
    for rel in PAGES + ["app.py", "ui.py"]:
        path = ROOT / rel
        assert path.exists(), rel
        ast.parse(path.read_text(encoding="utf-8"), filename=rel)


def test_app_registers_four_pages():
    tree = ast.parse((ROOT / "app.py").read_text(encoding="utf-8"))
    paths = [node.args[0].value for node in ast.walk(tree)
             if isinstance(node, ast.Call) and getattr(node.func, "attr", "") == "Page"]
    assert paths == PAGES


def test_ui_page_constants_point_to_real_pages():
    import re
    text = (ROOT / "ui.py").read_text(encoding="utf-8")
    for target in re.findall(r'PAGE_\w+ = "([^"]+)"', text):
        assert target in PAGES, target


def test_no_disease_detection_code():
    forbidden = ("disease", "diagnos")
    for path in ROOT.rglob("*.py"):
        if "tests" in path.parts:
            continue
        low = path.read_text(encoding="utf-8").lower()
        for word in forbidden:
            assert word not in low, f"{word} found in {path.relative_to(ROOT)}"

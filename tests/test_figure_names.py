"""Keep rebuild order from silently changing the image a result links to."""
import ast
from pathlib import Path
import unittest


class FigureNames(unittest.TestCase):
    def test_distinct_destinations(self):
        directory = Path(__file__).resolve().parents[1]/"figures"
        outputs = {}
        for path in sorted(directory.glob("*.py")):
            code = ast.parse(path.read_text(encoding="utf8"))
            for node in ast.walk(code):
                if not isinstance(node,ast.Call) or not isinstance(node.func,ast.Name):
                    continue
                name = node.func.id
                if path.name=="crowding.py" and name=="save":
                    # This module forwards the last argument from legend().
                    continue
                if name=="save" or (name=="legend" and path.name=="crowding.py"):
                    field = node.args[-1]
                    self.assertIsInstance(field,ast.Constant,path)
                    key = field.value
                    self.assertIsInstance(key,str,path)
                    self.assertNotIn(key,outputs,f"{path} and {outputs.get(key)} both write {key}")
                    outputs[key] = path
        self.assertEqual(set(outputs),{p.stem for p in (directory/"png").glob("*.png")})

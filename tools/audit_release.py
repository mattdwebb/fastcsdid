"""Check distributed source against the documented public API allowlists."""
import ast
from pathlib import Path
import re

root = Path(__file__).resolve().parents[1]
failures = []


def require_equal(actual, expected, description):
    if actual != expected:
        failures.append(f"{description}: expected {sorted(expected)}, found {sorted(actual)}")


runtime_names = {
    "R/R": set("aggregate.R att-map.R collapse.R compiled-design.R data.R diagnostics.R "
               "did-inference.R evaluate.R fit.R influence.R jackknife.R key-cache.R "
               "native-cluster.R nonlinear-estimators.R nonlinear-jackknife.R propensity-blocks.R "
               "propensity-logit.R regression-blocks.R regression-data.R regression-jackknife.R "
               "simulate.R utils.R".split()),
    "python/fastcsdidpy": {"__init__.py", "core.py", "inference.py", "prepared.py", "probability.py"},
    "stata": {"fastcsdid.ado"},
}
files = []
for directory, expected in runtime_names.items():
    extension = ".R" if directory == "R/R" else ".py" if directory.startswith("python/") else ".ado"
    found = list((root / directory).glob("*" + extension))
    require_equal({p.name for p in found}, expected, directory + " runtime files")
    files.extend(found)

namespace = root / "R/NAMESPACE"
exports = set(re.findall(r"^export\(([^)]+)\)$", namespace.read_text(encoding="utf-8"), re.M))
require_equal(exports, set("aggregate_att collapse_rcs compile_att_map evaluate_assignment fast_csdid "
    "fit_csdid_moments fit_csdid_moments_point inference_comparison influence_function "
    "jackknife_cluster_table jackknife_covariance jackknife_influence_summary rif did_design "
    "did_point did_jackknife did_native_cluster".split()), "R exports")
r_fit = (root / "R/R/fit.R").read_text(encoding="utf-8")
declarations = re.findall(r"inference\s*=\s*c\(([^)]+)\)", r_fit)
if len(declarations) != 4:
    failures.append("Expected four R inference argument declarations")
for declaration in declarations:
    require_equal(set(re.findall(r'"([^"]+)"', declaration)), {"jackknife", "none"}, "R inference choices")

python_init = ast.parse((root / "python/fastcsdidpy/__init__.py").read_text(encoding="utf-8"))
public = [node for node in python_init.body if isinstance(node, ast.Assign)
          and any(isinstance(target, ast.Name) and target.id == "__all__" for target in node.targets)]
if len(public) != 1:
    failures.append("Expected one explicit Python export list")
else:
    require_equal(set(ast.literal_eval(public[0].value)),
                  {"fit", "IdentificationError", "influence_function", "rif", "prepare_estimator"}, "Python exports")
python_core = ast.parse((root / "python/fastcsdidpy/core.py").read_text(encoding="utf-8"))
prepare = next(node for node in python_core.body if isinstance(node, ast.FunctionDef) and node.name == "_prepare_inputs")
allowed = next(node for node in prepare.body if isinstance(node, ast.Assign)
               and any(isinstance(target, ast.Name) and target.id == "allowed" for target in node.targets))
require_equal(set(ast.literal_eval(allowed.value)), {"method", "est_method", "control_group", "weights",
              "never_treated", "inference", "null", "anticipation", "jackknife_method", "jackknife_support"}, "Python options")
inference = ast.parse((root / "python/fastcsdidpy/inference.py").read_text(encoding="utf-8"))
function = next(node for node in inference.body if isinstance(node, ast.FunctionDef) and node.name == "add_inference")
bundles = next(node for node in function.body if isinstance(node, ast.Assign)
               and any(isinstance(target, ast.Name) and target.id == "bundles" for target in node.targets))
if ast.literal_eval(bundles.value) != {"none": [], "point": [], "standard": ["native", "jackknife"]}:
    failures.append("Python inference bundles differ from the documented API")
guards = [node.test.right for node in function.body if isinstance(node, ast.If)
          and isinstance(node.test, ast.BinOp) and isinstance(node.test.op, ast.Sub)]
if len(guards) != 1 or set(ast.literal_eval(guards[0])) != {"native", "jackknife"}:
    failures.append("Python inference must reject methods outside its documented allowlist")

stata = (root / "stata/fastcsdid.ado").read_text(encoding="utf-8")
lines = stata.splitlines()
start = next(i for i, line in enumerate(lines) if line.strip().startswith("syntax "))
parts = []
for line in lines[start:]:
    parts.append(line.replace("///", " "))
    if not line.rstrip().endswith("///"):
        break
options = " ".join(parts).split(",", 1)[1]
options = re.sub(r"\([^)]*\)", "", options)
require_equal(set(re.findall(r"[A-Za-z]+", options.lower())),
              {"time", "gvar", "cluster", "covariates", "weights", "method", "control",
               "eventwindow", "jackknife", "jksupport", "pointonly"}, "Stata command options")
package = root / "stata/fastcsdid.pkg"
require_equal(set(re.findall(r"^f\s+(\S+)", package.read_text(encoding="utf-8"), re.M)),
              {"fastcsdid.ado", "fastcsdid.sthlp"}, "Stata distribution files")
files.extend([namespace, package])
if failures:
    raise SystemExit("\n".join(failures))
print(f"PASS: {len(files)} runtime/API files conform to the documented API allowlists.")

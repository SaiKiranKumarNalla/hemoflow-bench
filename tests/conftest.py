
# Torch-dependent legacy test modules are skipped when torch is not installed (e.g. the CPU-only CI runner).
import importlib.util as _ilu

collect_ignore = [] if _ilu.find_spec("torch") else [
    "test_dataset_surrogate.py", "test_microchannel_pinn.py", "test_pinn_problem.py"]

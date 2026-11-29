"""Deprecated shim for :mod:`hemoflow.ml.pinn.microchannel`'s entry point.

Run inside the Linux VM (OrbStack machine `dev`), from the repo root:
    /root/venv-rbc/bin/python -m pinn.run_microchannel
or:
    /root/venv-rbc/bin/python pinn/run_microchannel.py
"""
from hemoflow.ml.pinn.microchannel import main

if __name__ == "__main__":
    main()

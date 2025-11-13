import os, sys
here = os.path.dirname(__file__)
if here not in sys.path:
    sys.path.append(here)
from figures import generate_all

if __name__ == "__main__":
    BASE = os.path.dirname(os.path.dirname(__file__))
    FIG  = os.path.join(BASE, "out", "figures")
    TAB  = os.path.join(BASE, "out", "tables")
    generate_all(FIG, TAB)
    print("Generated outputs in:", FIG, "and", TAB)

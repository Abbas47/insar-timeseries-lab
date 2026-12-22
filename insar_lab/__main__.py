import argparse
from .analysis import demo, run


def main():
    p = argparse.ArgumentParser(description="Quality-filter and fit existing InSAR LOS displacement time series")
    sub = p.add_subparsers(dest="command", required=True)
    d = sub.add_parser("demo")
    d.add_argument("--output", default="demo-output")
    r = sub.add_parser("run")
    r.add_argument("--csv", required=True)
    r.add_argument("--reference", required=True, help="Point ID assumed stable; subtracted at matching epochs")
    r.add_argument("--output", required=True)
    r.add_argument("--min-coherence", type=float, default=.6)
    r.add_argument("--seasonal", action="store_true")
    a = vars(p.parse_args())
    command = a.pop("command")
    (demo if command == "demo" else run)(**a)


if __name__ == "__main__":
    main()

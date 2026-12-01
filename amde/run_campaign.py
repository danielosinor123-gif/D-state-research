import argparse

from amde.loop import run_campaign

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--max", type=int, default=80)
    ap.add_argument("--model", default="small")
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--relax-steps", type=int, default=80)
    ap.add_argument("--md-steps", type=int, default=40)
    ap.add_argument("--eform-min", type=float, default=-0.2)
    ap.add_argument("--hull-max", type=float, default=0.15)
    ap.add_argument("--lind-max", type=float, default=0.15)
    args = ap.parse_args()
    run_campaign(max_candidates=args.max, model=args.model, start=args.start,
                 relax_steps=args.relax_steps, md_steps=args.md_steps,
                 eform_min=args.eform_min, hull_max=args.hull_max, lind_max=args.lind_max)

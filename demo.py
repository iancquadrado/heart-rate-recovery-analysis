"""Fit one synthetic recovery. For the paired experiment use recovery.benchmark."""
from argparse import ArgumentParser

from recovery.models import fit
from recovery.signal import Case, metrics, simulate


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--tau", type=float, default=45, help="True time constant in seconds")
    parser.add_argument("--delay", type=int, default=5, help="Sensor delay in seconds")
    parser.add_argument("--duration", type=int, default=120, help="Window in seconds")
    parser.add_argument("--noise", type=float, default=2., help="Noise SD in bpm")
    parser.add_argument("--smooth", type=int, default=1, help="Trailing filter length in samples at 1 Hz")
    parser.add_argument("--step", type=int, default=1, help="Reporting interval in seconds")
    parser.add_argument("--missing", type=float, default=0, help="Probability of losing a sample after t=0")
    parser.add_argument("--seed", type=int, default=2026)
    args = vars(parser.parse_args())
    seed = args.pop("seed")
    try:
        c = Case(**args)
        t, y = simulate(c, seed)
        d = metrics(t, y)
        print(f"Synthetic HR | true tau = {c.tau:g} s | delay = {c.delay} s | n = {len(t)}")
        print("Missing values are shown as nan.")
        for k, v in d.items():
            print(f"{k:20s} {v:9.2f}")
        for model in ("mono", "delayed", "bi"):
            _, f = fit(t, y, model)
            print(f"\n{model} | residual RMSE = {f['rmse_bpm']:.2f} bpm | "
                  f"iid AICc = {f['aicc_iid']:.2f} | bound = {f['bound']}")
            if model == "bi":
                print(f"  fast = {f['fast_s']:.2f} s | slow = {f['slow_s']:.2f} s")
            else:
                print(f"  tau = {f['tau_hat_s']:.2f} s | asymptote = {f['hr_inf_bpm']:.2f} bpm")
                if model == "delayed":
                    print(f"  fitted delay = {f['delay_hat_s']:.2f} s")
        print("\nAICc assumes independent Gaussian residuals. Inspect limits and residuals first.")
    except (ValueError, RuntimeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

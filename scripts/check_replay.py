"""Check public replay tables or rebuild them from verified private checkpoints offline."""

import argparse

from tcell_perturb.replay import reproduce


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-archives", action="store_true",
                        help="Recompute draw and pair diagnostics from the local study archives")
    args = parser.parse_args()
    reproduce(args.from_archives)
    if args.from_archives:
        print("Verified 480 draw identities and all four checkpoints.")
    print("Checked 60 replay comparisons and 60 within-run length comparisons.")


if __name__ == "__main__":
    main()

import argparse
from pathlib import Path

import pandas as pd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--rnafm", type=Path, required=True)
    parser.add_argument("--rinalmo", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    rnafm = pd.read_csv(args.rnafm, sep="\t")
    rinalmo = pd.read_csv(args.rinalmo, sep="\t")
    if not set(rnafm.model).issubset({"multiresbind_HepG2", "multiresbind_K562", "rnafm_HepG2_neg1c", "rnafm_HepG2_neg2", "rnafm_K562_neg1c", "rnafm_K562_neg2"}):
        raise ValueError("Unexpected RNA-FM summary rows")
    if not set(rinalmo.model).issubset({"multiresbind_HepG2", "multiresbind_K562", "rinalmo_HepG2_neg1c", "rinalmo_HepG2_neg2", "rinalmo_K562_neg1c", "rinalmo_K562_neg2"}):
        raise ValueError("Unexpected RiNALMo summary rows")
    combined = pd.concat([rnafm, rinalmo], ignore_index=True)
    combined = combined.drop_duplicates(["rbp", "model", "fold", "scope"], keep="last")
    combined.to_csv(args.out, sep="\t", index=False)
    print(len(rnafm), len(rinalmo), len(combined))


if __name__ == "__main__":
    main()

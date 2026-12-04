import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    work = args.root / "e1_multiresbind_cross_cell_20261204"
    tiles = pd.read_csv(work / "tiles.tsv.gz", sep="\t")
    valid = tiles.valid.to_numpy(dtype=bool)
    region_codes, region_names = pd.factorize(tiles.region_id, sort=True)
    for rbp in ("DDX52", "LARP7", "SSB"):
        with np.load(args.out / f"{rbp}.npz") as base:
            target, igg, empty, enrichment = base["target"], base["igg"], base["empty"], base["enrichment"]
            multi = {cell: base[cell] for cell in ("HepG2", "K562")}
        with np.load(args.out / f"{rbp}_rnafm_heads.npz") as heads:
            rnafm = {cell: heads[f"rnafm_{cell}_neg1c"] for cell in ("HepG2", "K562")}
        with np.load(args.out / f"{rbp}_rinalmo_heads.npz") as heads:
            rinalmo = {cell: heads[f"rinalmo_{cell}_neg1c"] for cell in ("HepG2", "K562")}
        with np.load(args.out / f"{rbp}_parnet_pen0.npz") as parnet:
            par = {cell: parnet[f"parnet_pen0_{cell}"] for cell in ("HepG2", "K562")}
        covered = valid & ((target + igg + empty) > 0)
        positive = covered & (enrichment > 0)
        high = np.zeros(len(tiles), dtype=bool)
        high[positive] = enrichment[positive] >= np.quantile(enrichment[positive], 0.9)
        take = np.flatnonzero(covered)
        np.savez_compressed(
            args.out / f"{rbp}_covered_predictions.npz",
            tile_index=take.astype(np.int32),
            region_code=region_codes[take].astype(np.int32),
            fold=tiles.fold.to_numpy()[take].astype(np.int8),
            target=target[take].astype(np.float32),
            igg=igg[take].astype(np.float32),
            enrichment=enrichment[take].astype(np.float32),
            high=high[take],
            multi_hepg2=multi["HepG2"][take].astype(np.float32),
            multi_k562=multi["K562"][take].astype(np.float32),
            rnafm_hepg2=rnafm["HepG2"][take].astype(np.float32),
            rnafm_k562=rnafm["K562"][take].astype(np.float32),
            rinalmo_hepg2=rinalmo["HepG2"][take].astype(np.float32),
            rinalmo_k562=rinalmo["K562"][take].astype(np.float32),
            parnet_hepg2=par["HepG2"][take].astype(np.float32),
            parnet_k562=par["K562"][take].astype(np.float32),
        )
        pd.DataFrame({"region_code": range(len(region_names)), "region_id": region_names}).to_csv(args.out / f"{rbp}_region_map.tsv", sep="\t", index=False)
        print(rbp, len(take), flush=True)


if __name__ == "__main__":
    main()

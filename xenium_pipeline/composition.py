"""Cell-type / niche composition per sample and a check of the experimental design."""
from __future__ import annotations

import anndata as ad
import pandas as pd


def proportions(adata: ad.AnnData, key: str = "cell_type", by: str = "sample") -> pd.DataFrame:
    return pd.crosstab(adata.obs[by], adata.obs[key], normalize="index")


def design_summary(obs: pd.DataFrame) -> dict:
    per_cond = obs.groupby("condition", observed=True)["sample"].nunique()
    n_cond = int((per_cond > 0).sum())
    min_rep = int(per_cond.min()) if len(per_cond) else 0
    if n_cond < 2:
        msg = "Only one condition: a comparison between conditions does not apply."
        testable = False
    elif min_rep < 2:
        msg = ("At least one condition has a single sample: proportions can be described but NOT compared "
               "statistically (biological replicates are needed; the unit is the sample, not the cell).")
        testable = False
    elif min_rep < 3:
        msg = ("Two replicates per condition: a test is possible but with very low power. "
               "Use compositional methods with the sample as the unit (e.g. propeller, scCODA).")
        testable = True
    else:
        msg = ("Enough replicates for a compositional test with the sample as the unit "
               "(e.g. propeller, scCODA).")
        testable = True
    return {"samples_per_condition": per_cond.to_dict(), "message": msg, "testable": testable}

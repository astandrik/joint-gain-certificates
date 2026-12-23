# Data and attribution

Bruce Zhang and David Gems (2026), [Slowed Gompertzian ageing in long-lived *C. elegans* results from expansion of decrepitude, not decelerated ageing](https://doi.org/10.1038/s41467-026-71780-7), Nature Communications 17, 5182. [Article and supporting material at PubMed Central](https://pmc.ncbi.nlm.nih.gov/articles/PMC13254367/).

The [public Source Data workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13254367.1/41467_2026_71780_MOESM4_ESM.xlsx) is an external input. Save the file outside this checkout. The following command downloads only that workbook to a new temporary folder.

```sh
work="$(mktemp -d)"
input="$work/41467_2026_71780_MOESM4_ESM.xlsx"
curl --fail --location --proto '=https' --proto-redir '=https' \
  'https://pmc-oa-opendata.s3.amazonaws.com/PMC13254367.1/41467_2026_71780_MOESM4_ESM.xlsx' \
  --output "$input"
python3 -IB replay.py --source "$input"
```

The pinned file has 239480 bytes. See [input.sha256](input.sha256) for the required digest. If a later workbook differs, investigate the change before rerunning the analysis. The programs reject a different version.

The article is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), subject to the exceptions described in it. The workbook remains with the provider. The calculations use the Data sheet, trials 4–6, covering 2600 records in 72 groups. We construct 30 comparisons in each of three trials. Joint measurements remain paired within records. We transform recorded times into feasible endpoints, compute new statistics and report aggregate tables, integer counts and optimal transport witnesses. The latter use anonymous within-arm row indices in workbook order. Source observations are not republished. The 120-day horizon and three-day tolerances in the main comparison are analytical choices.

The main illustration uses 117 daf-2(e1370) animals and 106 N2 controls at 25 °C without carbenicillin. The alternative completion rules retain accrued movement only under an explicit extra assumption. No endorsement or involvement of the source authors is implied.

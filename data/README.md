# Data

`canada_owid_2021-11-01_2022-06-30.csv`: Canada rows of Our World in Data's
`owid-covid-data.csv`, 2021-11-01 to 2022-06-30 (242 rows). Columns and values are copied unchanged.

## Source and version
- Our World in Data COVID-19 dataset, final GitHub snapshot (OWID stopped updating it
  on 19 Aug 2024; the last date in this copy is 2024-08-04). https://github.com/owid/covid-19-data
- Original file: `owid-covid-data.csv` as committed in 6263c16 (removed in 791afa0),
  102,889,431 bytes, SHA-256 9012f7faa3755733a2e637e17a1e8e131b80f6e0dc319ec08ea34b0a27e04e6b.
- Confirmed cases in this version come from the WHO COVID-19 Dashboard (OWID switched to
  WHO on 10 Mar 2023). For Canada, `new_cases` is a **weekly** total posted on Sundays,
  with 0 on the other six days. A fresh OWID download may not match this file.

## Licence
OWID data is CC BY 4.0: credit "Our World in Data". The case counts originate from the
WHO COVID-19 Dashboard and remain subject to WHO's terms.

## Recreate
```sh
git show 6263c16:owid-covid-data.csv \
  | awk -F, 'BEGIN{OFS=","; print "location,date,new_cases,total_cases,population"}
             $1=="CAN" && $4>="2021-11-01" && $4<="2022-06-30" {print $3,$4,$6,$5,$63}' \
  > data/canada_owid_2021-11-01_2022-06-30.csv
shasum -a 256 data/canada_owid_2021-11-01_2022-06-30.csv
# ad1d0b7e9dff8d64ffd81c72f03f768e4f04e1fce2bd52186f98da3cc8ec3bb9
```

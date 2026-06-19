# Data Description

## Dataset

The processed dataset used for estimation is `replication_panel_data.xlsx`
in this folder. This file contains the cleaned, log-transformed, and
annotated panel used in all estimation scripts. It was constructed from
the raw sources described below.

## Variables

| Column | Variable | Unit | Source |
|--------|----------|------|--------|
| ISO3 | ISO 3-letter country code | — | — |
| country | Country name | — | — |
| Year | Calendar year | — | — |
| p_mean | Annual mean day-ahead wholesale electricity price | EUR/MWh | Ember |
| p_sd | Within-year SD of monthly day-ahead prices (volatility) | EUR/MWh | Ember |
| vre_pct | Variable renewable energy share (wind + solar) | % of generation | Ember |
| wind_pct | Wind generation share | % of generation | Ember |
| solar_pct | Solar PV generation share | % of generation | Ember |
| gas_share_pct | Natural gas share of generation | % | Ember |
| demand_twh | Total electricity demand | TWh | Ember |
| interconnect_intensity | Cross-border interconnection capacity / peak demand | ratio | IRENA |
| p_gas_eur | European natural gas price (TTF/NBP benchmark) | USD/mmbtu | World Bank |
| gdp_pc | GDP per capita (current USD) | USD | World Bank |
| storage_intensity | Pumped hydro installed capacity / peak demand | ratio | IRENA |
| ln_p | Natural log of p_mean | log EUR/MWh | Constructed |
| ln_p_sd | Natural log of p_sd | log EUR/MWh | Constructed |
| ln_demand | Natural log of demand_twh | log TWh | Constructed |
| ln_gdp_pc | Natural log of gdp_pc | log USD | Constructed |
| ln_gas | Natural log of p_gas_eur | log USD/mmbtu | Constructed |
| vre_group | VRE penetration sub-panel tag | high/low | Constructed |
| geo_group | Geographic cluster tag | nordic/continental/mediterranean | Constructed |
| period_group | Temporal sub-panel tag | pre_crisis/co_crisis | Constructed |

## Data Sources and Download Instructions

### Ember — Electricity prices, generation mix, demand

- **URL:** https://ember-energy.org/data/yearly-electricity-data/
- **Variables:** p_mean, p_sd (calculated from monthly data), vre_pct, wind_pct,
  solar_pct, gas_share_pct, demand_twh
- **Access:** Free download; select "Yearly Electricity Data" > download CSV
- **Date accessed:** March 2025
- **Instructions:** Download the yearly country-level CSV, filter to European
  countries 2015-2024, compute annual mean and within-year SD from monthly
  price columns

### World Bank — GDP per capita

- **URL:** https://data.worldbank.org/indicator/NY.GDP.PCAP.CD
- **Variable:** gdp_pc (GDP per capita, current USD)
- **Access:** Free download via WDI API or direct CSV export
- **Instructions:** Select indicator `NY.GDP.PCAP.CD`, download for all countries
  2015-2024

### World Bank Pink Sheet — Natural gas prices

- **URL:** https://www.worldbank.org/en/research/commodity-markets
- **Variable:** p_gas_eur (European natural gas price, TTF/NBP benchmark)
- **Access:** Free download; select "Commodity Price Data (Pink Sheet)"
- **Note:** This is a cross-section-invariant variable (same value for all
  countries in a given year); enter as USD/mmbtu

### IRENA — Renewable capacity data

- **URL:** https://www.irena.org/Data/Downloads/IRENASTAT
- **Variables:** interconnect_intensity (interconnection capacity / peak demand),
  storage_intensity (pumped hydro capacity / peak demand)
- **Access:** Free registration required; download "Capacity Statistics"
- **Instructions:** Download installed capacity by country and technology;
  calculate ratios using national peak demand from Ember

## Sample Characteristics

- **Countries (N=28):** AUT, BEL, BGR, CHE, CZE, DEU, DNK, ESP, EST, FIN,
  FRA, GBR, GRC, HRV, HUN, IRL, ITA, LTU, LVA, LUX, NLD, NOR, POL, PRT,
  ROU, SVK, SVN, SWE
- **Time period:** 2015-2024 (annual)
- **Total observations:** 273 (slightly unbalanced)
- **Unbalanced countries:** BGR, GBR, HRV, IRL (T < 10 due to missing price data
  in earlier years)

## Geographic Clusters

| Cluster | Countries |
|---------|-----------|
| Nordic | NOR, SWE, FIN, DNK, EST, LVA, LTU |
| Continental | DEU, FRA, AUT, CHE, BEL, NLD, LUX, CZE, POL, HUN, SVK, SVN |
| Mediterranean | ESP, PRT, ITA, GRC, BGR, ROU, HRV, IRL, GBR |

## Notes

- Missing values arise from incomplete price reporting in pre-2019 years for
  some Eastern European and smaller markets
- The natural gas price (ln_gas) is country-invariant, varying only in the
  time dimension — it enters all estimators as a time series, not a panel
- All log transformations use natural logarithm
- VRE share is entered as a proportion (0–1) in estimation scripts after
  dividing vre_pct by 100

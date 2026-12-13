"""Map NWS/RIDOH heat-alert criteria onto the XIS daily-mean exposure scale.
Proxy 'station' = XIS at ZCTA 02886 (Warwick, contains TF Green / KPVD).
Usage: python3 alert_lookup.py [path/to/RI_zip_daily_xis_population_weighted.csv] [ZCTA]
"""
import os, sys, numpy as np, pandas as pd
f = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.environ.get("RI_HEAT_PROJECT", "."), "RI_zip_daily_xis_population_weighted.csv")
STN = sys.argv[2] if len(sys.argv) > 2 else "02886"
c2f = lambda c: c * 9 / 5 + 32
d = pd.read_csv(f, dtype={"ZCTA5CE20": str}, parse_dates=["date"],
                usecols=["date", "ZCTA5CE20", "pop_covered", "temp_mean_C_pw", "temp_max_C_pw", "heatindex_max_cK_pw"])
d = d[(d.date.dt.year.between(2005, 2019)) & (d.date.dt.month.between(5, 9))]
d["himax_F"] = c2f(d.heatindex_max_cK_pw / 100 - 273.15)
d["tmax_F"] = c2f(d.temp_max_C_pw)

# statewide daily mean (population-weighted across ZCTAs) = exposure scale
sw = d.groupby("date").apply(lambda g: np.average(g.temp_mean_C_pw, weights=g.pop_covered), include_groups=False).rename("state_mean_C")
s = d[d.ZCTA5CE20 == STN].set_index("date")[["temp_mean_C_pw", "tmax_F", "himax_F"]].join(sw).sort_index()

def in_run(flag, k=2):
    """True on days belonging to a run of >= k consecutive calendar days with flag."""
    flag = flag.astype(bool)
    consec = flag.index.to_series().diff().dt.days.eq(1)
    grp = (~(flag & consec & flag.shift(fill_value=False))).cumsum()
    runlen = flag.groupby(grp).transform("sum")
    return flag & (runlen >= k)

s["advisory"] = (s.himax_F >= 100) | in_run(s.himax_F >= 95, 2)
s["warning"] = s.himax_F >= 105
s["ridoh_extreme"] = in_run(s.tmax_F > 90, 2)

ny = 15
zd = d.temp_mean_C_pw
print(f"ZCTA-day percentiles of daily mean (check vs 23.8/25.6/27.5): "
      f"{zd.quantile(.85):.1f} / {zd.quantile(.95):.1f} / {zd.quantile(.99):.1f} C")
rows = []
for k in ["advisory", "warning", "ridoh_extreme"]:
    x = s.loc[s[k]]
    rows.append(dict(criterion=k, days_per_season=len(x) / ny,
                     stn_mean_C_median=x.temp_mean_C_pw.median(),
                     state_mean_C_min=x.state_mean_C.min(), state_mean_C_p25=x.state_mean_C.quantile(.25),
                     state_mean_C_median=x.state_mean_C.median(),
                     share_ZCTAdays_at_or_above_median=(zd >= x.state_mean_C.median()).mean() * 100))
out = pd.DataFrame(rows).round(2)
print(out.to_string(index=False))
s.reset_index().to_csv("alert_days_KPVDproxy_2005_2019.csv", index=False)
out.to_csv("alert_threshold_lookup.csv", index=False)
print("wrote alert_days_KPVDproxy_2005_2019.csv (one row per date; flags) and alert_threshold_lookup.csv")

# B_kal + S_kal GNSS LogWin Filter

A QGIS Processing plugin for GNSS time-series filtering, RINEX positioning, and **Basar-Kalman (`B_opt` & `B_kal 0-K`)** carrier-phase ambiguity search-space reduction.

## Algorithms Included

1. **B_kal + S_kal LogWin Vector Filter**
   - Filters any numeric attribute series (`dE`, `dN`, `dU`, `phase_res`, etc.) on a QGIS vector layer using median (`B_kal`), MAD (`S_kal`), and logarithmic damping (`LogWin`).
   - Appends `lw_filt`, `lw_low`, `lw_high`, and `is_clamped`.

2. **B_kal + S_kal LogWin CSV Filter**
   - Filters a numeric column in a GNSS epoch CSV file and writes a filtered CSV.
   - Optionally generates a QGIS Point layer from coordinate columns (`lon/lat`, `easting/northing`, `x/y`).

3. **B_kal + S_kal LogWin RINEX to Points**
   - Reads RINEX v2/v3/v4 observation files (`.obs`, `.rnx`, `.26o`, etc.).
   - When paired with a RINEX GPS navigation file (`.nav`, `.26n`, `brdc`), solves epoch-by-epoch GPS pseudorange Single Point Positioning (SPP) with Klobuchar ionospheric, Saastamoinen tropospheric, and Sagnac corrections, and outputs LogWin-filtered `WGS84` points.

4. **B_opt + B_kal LAMBDA vs Basar-Kalman**
   - Reads dual-frequency RINEX 3 GPS observations (`C1C`/`L1C`/`C2W`/`L2W`) and computes Melbourne-Wübbena wide-lane float ambiguities.
   - Compares **Classical LAMBDA** (Z-decorrelation + lattice search) against **Basar-Kalman (`B_opt`)** and **Zero-Shift Calibrated Basar-Kalman (`B_kal 0-K`)**, reporting candidate counts, solve times (ms), speedup factors, and station geometry in QGIS (`EPSG:4326`) plus an optional CSV benchmark report.

## License

GNU General Public License v3.0 (GPL-3.0)

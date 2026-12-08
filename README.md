# B_kal + S_kal GNSS LogWin Filter

A QGIS Processing plugin that applies the **B_kal + S_kal** robust dynamic envelope and **LogWin** logarithmic damping clamp to GNSS time series across vector layers, CSV files, and RINEX observation/navigation files.

## Algorithms Included

1. **B_kal + S_kal LogWin Vector Filter**
   - Filters any numeric attribute series (`dE`, `dN`, `dU`, `phase_res`, etc.) on a QGIS vector layer.
   - Appends `lw_filt`, `lw_low`, `lw_high`, and `is_clamped`.

2. **B_kal + S_kal LogWin CSV Filter**
   - Filters a numeric column in a GNSS epoch CSV file and writes a filtered CSV.
   - Optionally generates a QGIS Point layer from coordinate columns (with auto-detection for `lon/lat`, `easting/northing`, `x/y`).

3. **B_kal + S_kal LogWin RINEX to Points**
   - Reads RINEX v2/v3/v4 observation files (`.obs`, `.rnx`, `.26o`, etc.).
   - When paired with a RINEX GPS navigation file (`.nav`, `.26n`, `brdc`), performs epoch-by-epoch GPS pseudorange Single Point Positioning (SPP) with Klobuchar ionospheric, Saastamoinen tropospheric, and Sagnac corrections.
   - Outputs WGS84 (`EPSG:4326`) points with raw and LogWin-filtered coordinates (`lat_raw`, `lon_raw`, `lat_filt`, `lon_filt`, `dE`, `dN`, `dU`, `lw_filt`, `is_clamped`).

## License

GNU General Public License v3.0 (GPL-3.0)

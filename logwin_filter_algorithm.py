import csv
import datetime
import math
import os
import re
import numpy as np
from qgis.core import (
    QgsProcessing,
    QgsProcessingAlgorithm,
    QgsProcessingException,
    QgsProcessingParameterCrs,
    QgsProcessingParameterEnum,
    QgsProcessingParameterFeatureSource,
    QgsProcessingParameterFile,
    QgsProcessingParameterField,
    QgsProcessingParameterNumber,
    QgsProcessingParameterString,
    QgsProcessingParameterFeatureSink,
    QgsProcessingParameterFileDestination,
    QgsCoordinateReferenceSystem,
    QgsFeature,
    QgsFields,
    QgsField,
    QgsGeometry,
    QgsPointXY,
    QgsWkbTypes,
)
from qgis.PyQt.QtCore import QVariant


WGS84_A = 6378137.0
WGS84_F = 1.0 / 298.257223563
WGS84_E2 = WGS84_F * (2.0 - WGS84_F)
GM_WGS84 = 3.986005e14
OMEGA_E = 7.2921151467e-5
C_LIGHT = 299792458.0
F_REL = -4.442807633e-10
GPS_EPOCH = datetime.datetime(1980, 1, 6, 0, 0, 0)


def datetime_to_gps_week_tow(dt):
    delta = dt - GPS_EPOCH
    total_sec = delta.total_seconds()
    week = int(total_sec // 604800)
    tow = total_sec - week * 604800
    return week, tow


def ecef_to_geodetic(x, y, z):
    """Convert ECEF (X, Y, Z in meters) to WGS84 (lat_deg, lon_deg, height_m)."""
    p = math.hypot(x, y)
    if p < 1e-12:
        lat = math.copysign(math.pi / 2.0, z)
        lon = 0.0
        b = WGS84_A * (1.0 - WGS84_F)
        h = abs(z) - b
        return math.degrees(lat), math.degrees(lon), h

    lon = math.atan2(y, x)
    lat = math.atan2(z, p * (1.0 - WGS84_E2))
    for _ in range(10):
        sin_lat = math.sin(lat)
        n_val = WGS84_A / math.sqrt(1.0 - WGS84_E2 * sin_lat * sin_lat)
        h = p / math.cos(lat) - n_val
        lat_next = math.atan2(z, p * (1.0 - WGS84_E2 * (n_val / (n_val + h))))
        if abs(lat_next - lat) < 1e-13:
            lat = lat_next
            break
        lat = lat_next

    sin_lat = math.sin(lat)
    n_val = WGS84_A / math.sqrt(1.0 - WGS84_E2 * sin_lat * sin_lat)
    h = p / math.cos(lat) - n_val
    return math.degrees(lat), math.degrees(lon), h


def ecef_to_enu(x, y, z, x0, y0, z0):
    """Convert ECEF (x, y, z) to local ENU (dE, dN, dU) relative to (x0, y0, z0)."""
    lat0_deg, lon0_deg, _ = ecef_to_geodetic(x0, y0, z0)
    lat0 = math.radians(lat0_deg)
    lon0 = math.radians(lon0_deg)
    dx, dy, dz = x - x0, y - y0, z - z0
    sin_lat, cos_lat = math.sin(lat0), math.cos(lat0)
    sin_lon, cos_lon = math.sin(lon0), math.cos(lon0)

    de = -sin_lon * dx + cos_lon * dy
    dn = -sin_lat * cos_lon * dx - sin_lat * sin_lon * dy + cos_lat * dz
    du = cos_lat * cos_lon * dx + cos_lat * sin_lon * dy + sin_lat * dz
    return de, dn, du


def enu_to_ecef(de, dn, du, x0, y0, z0):
    """Convert local ENU (dE, dN, dU) relative to (x0, y0, z0) back to ECEF (X, Y, Z)."""
    lat0_deg, lon0_deg, _ = ecef_to_geodetic(x0, y0, z0)
    lat0 = math.radians(lat0_deg)
    lon0 = math.radians(lon0_deg)
    sin_lat, cos_lat = math.sin(lat0), math.cos(lat0)
    sin_lon, cos_lon = math.sin(lon0), math.cos(lon0)

    dx = -sin_lon * de - sin_lat * cos_lon * dn + cos_lat * cos_lon * du
    dy = cos_lon * de - sin_lat * sin_lon * dn + cos_lat * sin_lon * du
    dz = cos_lat * dn + sin_lat * du
    return x0 + dx, y0 + dy, z0 + dz


def _parse_rinex_floats(line, start, width, count):
    vals = []
    for k in range(count):
        chunk = line[start + k * width:start + (k + 1) * width].strip().replace("D", "E").replace("d", "e")
        if not chunk:
            vals.append(0.0)
        else:
            try:
                vals.append(float(chunk))
            except ValueError:
                vals.append(0.0)
    return vals


def parse_rinex_nav(nav_path):
    """Parse GPS broadcast ephemeris from RINEX v2 or v3/v4 navigation file."""
    eph_by_prn = {}
    ion_alpha = None
    ion_beta = None

    with open(nav_path, "r", encoding="utf-8", errors="replace") as f:
        lines = [ln.rstrip("\r\n") for ln in f]

    idx = 0
    n_lines = len(lines)
    rinex_ver = 2.0
    while idx < n_lines:
        line = lines[idx]
        idx += 1
        if "RINEX VERSION / TYPE" in line:
            try:
                rinex_ver = float(line[:9].strip())
            except ValueError:
                pass
        elif "ION ALPHA" in line:
            parts = line.split("ION ALPHA")[0].replace("D", "E").split()
            if len(parts) >= 4:
                try:
                    ion_alpha = [float(p) for p in parts[:4]]
                except ValueError:
                    pass
        elif "ION BETA" in line:
            parts = line.split("ION BETA")[0].replace("D", "E").split()
            if len(parts) >= 4:
                try:
                    ion_beta = [float(p) for p in parts[:4]]
                except ValueError:
                    pass
        elif "IONOSPHERIC CORR" in line and line.startswith("GPSA"):
            parts = line[5:].split("IONOSPHERIC CORR")[0].replace("D", "E").split()
            if len(parts) >= 4:
                try:
                    ion_alpha = [float(p) for p in parts[:4]]
                except ValueError:
                    pass
        elif "IONOSPHERIC CORR" in line and line.startswith("GPSB"):
            parts = line[5:].split("IONOSPHERIC CORR")[0].replace("D", "E").split()
            if len(parts) >= 4:
                try:
                    ion_beta = [float(p) for p in parts[:4]]
                except ValueError:
                    pass
        elif "END OF HEADER" in line:
            break

    while idx < n_lines:
        line = lines[idx]
        if not line.strip():
            idx += 1
            continue

        is_v3 = line[0].isalpha()
        if is_v3:
            sat_sys = line[0]
            if sat_sys != "G":
                # Skip non-GPS records (GLONASS/SBAS have 3 continuation lines, others have 7)
                idx += 4 if sat_sys in ("R", "S") else 8
                continue
            prn_str = line[:3].replace(" ", "0")
            try:
                yr = int(line[4:8])
                mo = int(line[9:11])
                dy = int(line[12:14])
                hr = int(line[15:17])
                mn = int(line[18:20])
                sc = float(line[21:23])
            except ValueError:
                idx += 1
                continue
            af0, af1, af2 = _parse_rinex_floats(line, 23, 19, 3)
            cont_offset = 4
        else:
            try:
                prn_num = int(line[:2])
                yy = int(line[3:5])
                yr = 2000 + yy if yy < 80 else 1900 + yy
                mo = int(line[6:8])
                dy = int(line[9:11])
                hr = int(line[12:14])
                mn = int(line[15:17])
                sc = float(line[17:22])
            except ValueError:
                idx += 1
                continue
            prn_str = f"G{prn_num:02d}"
            af0, af1, af2 = _parse_rinex_floats(line, 22, 19, 3)
            cont_offset = 3

        if idx + 7 >= n_lines:
            break

        orb = []
        for k in range(1, 8):
            orb.extend(_parse_rinex_floats(lines[idx + k], cont_offset, 19, 4))
        idx += 8

        sec_int = int(sc)
        usec = int(round((sc - sec_int) * 1e6))
        dt_toc = datetime.datetime(yr, mo, dy, hr, mn, sec_int, usec)
        week_toc, toc = datetime_to_gps_week_tow(dt_toc)

        eph_week = int(orb[18]) if orb[18] > 100 else week_toc
        eph = {
            "prn": prn_str,
            "week": eph_week,
            "toc": toc,
            "toc_abs": week_toc * 604800.0 + toc,
            "af0": af0,
            "af1": af1,
            "af2": af2,
            "crs": orb[1],
            "delta_n": orb[2],
            "m0": orb[3],
            "cuc": orb[4],
            "e": orb[5],
            "cus": orb[6],
            "sqrt_a": orb[7],
            "toe": orb[8],
            "cic": orb[9],
            "omega0": orb[10],
            "cis": orb[11],
            "i0": orb[12],
            "crc": orb[13],
            "omega": orb[14],
            "omega_dot": orb[15],
            "idot": orb[16],
            "health": orb[21],
            "tgd": orb[22],
        }
        eph["toe_abs"] = eph["week"] * 604800.0 + eph["toe"]
        eph_by_prn.setdefault(prn_str, []).append(eph)

    for prn_str in eph_by_prn:
        eph_by_prn[prn_str].sort(key=lambda e: e["toe_abs"])

    return eph_by_prn, ion_alpha, ion_beta


def _select_ephemeris(eph_list, t_abs):
    best = None
    best_dt = 1e18
    for eph in eph_list:
        if eph["health"] != 0.0:
            continue
        dt = abs(t_abs - eph["toe_abs"])
        if dt < best_dt:
            best_dt = dt
            best = eph
    if best is not None and best_dt <= 14400.0:
        return best
    return None


def _sat_pos_clock(eph, t_abs):
    a = eph["sqrt_a"] ** 2
    n0 = math.sqrt(GM_WGS84 / (a ** 3))
    n = n0 + eph["delta_n"]

    tk = t_abs - eph["toe_abs"]
    mk = eph["m0"] + n * tk
    e = eph["e"]
    ek = mk
    for _ in range(8):
        ek = mk + e * math.sin(ek)

    sin_ek = math.sin(ek)
    cos_ek = math.cos(ek)
    vk = math.atan2(math.sqrt(1.0 - e * e) * sin_ek, cos_ek - e)
    phi_k = vk + eph["omega"]

    sin_2p = math.sin(2.0 * phi_k)
    cos_2p = math.cos(2.0 * phi_k)
    uk = phi_k + eph["cus"] * sin_2p + eph["cuc"] * cos_2p
    rk = a * (1.0 - e * cos_ek) + eph["crs"] * sin_2p + eph["crc"] * cos_2p
    ik = eph["i0"] + eph["idot"] * tk + eph["cis"] * sin_2p + eph["cic"] * cos_2p

    xk_p = rk * math.cos(uk)
    yk_p = rk * math.sin(uk)
    omega_k = eph["omega0"] + (eph["omega_dot"] - OMEGA_E) * tk - OMEGA_E * eph["toe"]

    cos_ok = math.cos(omega_k)
    sin_ok = math.sin(omega_k)
    cos_ik = math.cos(ik)
    sin_ik = math.sin(ik)

    xs = xk_p * cos_ok - yk_p * cos_ik * sin_ok
    ys = xk_p * sin_ok + yk_p * cos_ik * cos_ok
    zs = yk_p * sin_ik

    tc = t_abs - eph["toc_abs"]
    dt_rel = F_REL * e * eph["sqrt_a"] * sin_ek
    dt_sv = eph["af0"] + eph["af1"] * tc + eph["af2"] * (tc * tc) + dt_rel - eph["tgd"]
    return xs, ys, zs, dt_sv


def _klobuchar_iono(lat_deg, lon_deg, az_rad, el_rad, tow, alpha, beta):
    if alpha is None or beta is None or el_rad <= 0.0:
        return 0.0
    el_sc = el_rad / math.pi
    lat_sc = lat_deg / 180.0
    lon_sc = lon_deg / 180.0

    psi = 0.0137 / (el_sc + 0.11) - 0.022
    phi_i = lat_sc + psi * math.cos(az_rad)
    phi_i = max(-0.416, min(0.416, phi_i))
    lam_i = lon_sc + (psi * math.sin(az_rad)) / math.cos(phi_i * math.pi)
    phi_m = phi_i + 0.064 * math.cos((lam_i - 1.617) * math.pi)

    t = 43200.0 * lam_i + tow
    t = t % 86400.0

    amp = alpha[0] + alpha[1] * phi_m + alpha[2] * (phi_m ** 2) + alpha[3] * (phi_m ** 3)
    if amp < 0.0:
        amp = 0.0
    per = beta[0] + beta[1] * phi_m + beta[2] * (phi_m ** 2) + beta[3] * (beta[3] if False else (phi_m ** 3))
    if per < 72000.0:
        per = 72000.0

    x = 2.0 * math.pi * (t - 50400.0) / per
    f = 1.0 + 16.0 * ((0.53 - el_sc) ** 3)
    if abs(x) < 1.57:
        delay_sec = f * (5e-9 + amp * (1.0 - (x * x) / 2.0 + (x ** 4) / 24.0))
    else:
        delay_sec = f * 5e-9
    return delay_sec * C_LIGHT


def parse_rinex_obs_epochs(obs_path):
    """Parse APPROX POSITION XYZ, metadata, and GPS L1 code observations from RINEX v2/v3/v4."""
    rinex_ver = 3.0
    marker_name = ""
    approx_xyz = None
    gps_obs_types = []
    v2_obs_types = []

    with open(obs_path, "r", encoding="utf-8", errors="replace") as f:
        lines = [ln.rstrip("\r\n") for ln in f]

    idx = 0
    n_lines = len(lines)
    while idx < n_lines:
        line = lines[idx]
        idx += 1
        if "RINEX VERSION / TYPE" in line:
            try:
                rinex_ver = float(line[:9].strip())
            except ValueError:
                pass
        elif "MARKER NAME" in line:
            marker_name = line.split("MARKER NAME")[0].strip()
        elif "APPROX POSITION XYZ" in line:
            parts = line.split("APPROX POSITION XYZ")[0].split()
            if len(parts) >= 3:
                try:
                    approx_xyz = (float(parts[0]), float(parts[1]), float(parts[2]))
                except ValueError:
                    pass
        elif "SYS / # / OBS TYPES" in line:
            sys_char = line[0]
            try:
                cnt = int(line[3:6])
            except ValueError:
                cnt = 0
            tokens = line[7:60].split()
            while len(tokens) < cnt and idx < n_lines:
                tokens.extend(lines[idx][7:60].split())
                idx += 1
            if sys_char == "G":
                gps_obs_types = tokens
        elif "# / TYPES OF OBSERV" in line:
            try:
                cnt = int(line[:6])
            except ValueError:
                cnt = 0
            tokens = line[6:60].split()
            while len(tokens) < cnt and idx < n_lines:
                tokens.extend(lines[idx][6:60].split())
                idx += 1
            v2_obs_types = tokens
        elif "END OF HEADER" in line:
            break

    def pick_code_idx(obs_list):
        for cand in ("C1C", "C1W", "C1P", "C1X", "C1Y", "C1", "P1"):
            if cand in obs_list:
                return obs_list.index(cand)
        return -1

    epochs = []
    if rinex_ver >= 3.0:
        c_idx = pick_code_idx(gps_obs_types)
        if c_idx < 0:
            return marker_name, approx_xyz, epochs
        while idx < n_lines:
            line = lines[idx]
            if not line.startswith(">"):
                idx += 1
                continue
            try:
                yr = int(line[2:6])
                mo = int(line[7:9])
                dy = int(line[10:12])
                hr = int(line[13:15])
                mn = int(line[16:18])
                sc = float(line[19:29])
                flag = int(line[30:32])
                nsat = int(line[32:35])
            except ValueError:
                idx += 1
                continue
            idx += 1
            if flag > 1:
                idx += nsat
                continue
            sec_int = int(sc)
            usec = int(round((sc - sec_int) * 1e6))
            dt_ep = datetime.datetime(yr, mo, dy, hr, mn, sec_int, usec)
            week, tow = datetime_to_gps_week_tow(dt_ep)
            sats = {}
            for _ in range(nsat):
                if idx >= n_lines:
                    break
                sline = lines[idx]
                idx += 1
                if not sline.startswith("G"):
                    continue
                prn = sline[:3].replace(" ", "0")
                pos = 3 + c_idx * 16
                chunk = sline[pos:pos + 14].strip()
                if chunk:
                    try:
                        pr = float(chunk)
                        if 1.0e6 < pr < 4.0e7:
                            sats[prn] = pr
                    except ValueError:
                        pass
            if len(sats) >= 4:
                epochs.append({
                    "epoch_str": dt_ep.strftime("%Y-%m-%d %H:%M:%S"),
                    "week": week,
                    "tow": tow,
                    "t_abs": week * 604800.0 + tow,
                    "sats": sats,
                })
    else:
        c_idx = pick_code_idx(v2_obs_types)
        if c_idx < 0:
            return marker_name, approx_xyz, epochs
        n_obs = len(v2_obs_types)
        lines_per_sat = max(1, (n_obs + 4) // 5)
        ep_re = re.compile(r"^\s(\d{2})\s+(\d{1,2})\s+(\d{1,2})\s+(\d{1,2})\s+(\d{1,2})\s+([\d.]+)\s+(\d)\s*(\d+)")
        while idx < n_lines:
            line = lines[idx]
            m = ep_re.match(line)
            if not m:
                idx += 1
                continue
            yy, mo, dy, hr, mn, sc_s, flag_s, nsat_s = m.groups()
            yr = 2000 + int(yy) if int(yy) < 80 else 1900 + int(yy)
            sc = float(sc_s)
            flag = int(flag_s)
            nsat = int(nsat_s)
            idx += 1
            if flag > 1:
                idx += nsat
                continue
            sat_str = line[32:68]
            while len(sat_str.replace(" ", "")) < nsat * 3 and idx < n_lines:
                sat_str += lines[idx][32:68]
                idx += 1
            prn_list = [sat_str[k * 3:(k + 1) * 3].strip() for k in range(nsat)]
            sec_int = int(sc)
            usec = int(round((sc - sec_int) * 1e6))
            dt_ep = datetime.datetime(yr, int(mo), int(dy), int(hr), int(mn), sec_int, usec)
            week, tow = datetime_to_gps_week_tow(dt_ep)
            sats = {}
            for prn in prn_list:
                obs_lines = lines[idx:idx + lines_per_sat]
                idx += lines_per_sat
                if not (prn.startswith("G") or prn.isdigit()):
                    continue
                prn_norm = f"G{int(prn):02d}" if prn.isdigit() else prn.replace(" ", "0")
                row_idx = c_idx // 5
                col_idx = c_idx % 5
                if row_idx < len(obs_lines):
                    chunk = obs_lines[row_idx][col_idx * 16:col_idx * 16 + 14].strip()
                    if chunk:
                        try:
                            pr = float(chunk)
                            if 1.0e6 < pr < 4.0e7:
                                sats[prn_norm] = pr
                        except ValueError:
                            pass
            if len(sats) >= 4:
                epochs.append({
                    "epoch_str": dt_ep.strftime("%Y-%m-%d %H:%M:%S"),
                    "week": week,
                    "tow": tow,
                    "t_abs": week * 604800.0 + tow,
                    "sats": sats,
                })

    return marker_name, approx_xyz, epochs


def solve_spp_epochs(obs_path, nav_path, elev_mask_deg=10.0, feedback=None):
    """Solve epoch-by-epoch GPS pseudorange SPP from RINEX OBS + NAV files."""
    eph_by_prn, ion_alpha, ion_beta = parse_rinex_nav(nav_path)
    marker_name, approx_xyz, epochs = parse_rinex_obs_epochs(obs_path)
    if not epochs:
        return []

    xr, yr, zr = approx_xyz if approx_xyz is not None else (WGS84_A, 0.0, 0.0)
    c_dt_rx = 0.0
    elev_mask_rad = math.radians(elev_mask_deg)
    solved = []
    total = len(epochs)

    for idx_ep, ep in enumerate(epochs):
        if feedback is not None and feedback.isCanceled():
            break

        t_rx_abs = ep["t_abs"]
        sat_items = []
        for prn, pr in ep["sats"].items():
            if prn not in eph_by_prn:
                continue
            t_tx_est = t_rx_abs - pr / C_LIGHT
            eph = _select_ephemeris(eph_by_prn[prn], t_tx_est)
            if eph is None:
                continue
            xs, ys, zs, dt_sv = _sat_pos_clock(eph, t_tx_est)
            t_tx_corr = t_tx_est - dt_sv
            xs, ys, zs, dt_sv = _sat_pos_clock(eph, t_tx_corr)
            tau = pr / C_LIGHT
            theta = OMEGA_E * tau
            xs_rot = xs * math.cos(theta) + ys * math.sin(theta)
            ys_rot = -xs * math.sin(theta) + ys * math.cos(theta)
            sat_items.append((pr, xs_rot, ys_rot, zs, dt_sv))

        if len(sat_items) < 4:
            continue

        pdop = 99.9
        n_used = 0
        converged = False
        for it in range(8):
            lat_r, lon_r, h_r = ecef_to_geodetic(xr, yr, zr)
            H_rows = []
            v_rows = []
            w_rows = []
            for pr, xs, ys, zs, dt_sv in sat_items:
                dx = xs - xr
                dy = ys - yr
                dz = zs - zr
                rho = math.sqrt(dx * dx + dy * dy + dz * dz)
                if rho < 1.0:
                    continue
                de, dn, du = ecef_to_enu(xs, ys, zs, xr, yr, zr)
                horiz = math.hypot(de, dn)
                el = math.atan2(du, horiz)
                az = math.atan2(de, dn)
                if it >= 1 and el < elev_mask_rad:
                    continue

                sin_el = max(math.sin(el), 0.1)
                tropo = 2.3 / sin_el if it >= 1 else 0.0
                iono = _klobuchar_iono(lat_r, lon_r, az, el, ep["tow"], ion_alpha, ion_beta) if it >= 1 else 0.0

                pred = rho + c_dt_rx
                obs_corr = pr + C_LIGHT * dt_sv - tropo - iono
                v_rows.append(obs_corr - pred)
                H_rows.append([-dx / rho, -dy / rho, -dz / rho, 1.0])
                w_rows.append(sin_el * sin_el)

            n_used = len(H_rows)
            if n_used < 4:
                break

            H = np.asarray(H_rows, dtype=float)
            v = np.asarray(v_rows, dtype=float)
            W = np.diag(w_rows)
            HTW = H.T @ W
            try:
                N_mat = HTW @ H
                dx_sol = np.linalg.solve(N_mat, HTW @ v)
            except np.linalg.LinAlgError:
                break

            xr += float(dx_sol[0])
            yr += float(dx_sol[1])
            zr += float(dx_sol[2])
            c_dt_rx += float(dx_sol[3])

            if float(np.linalg.norm(dx_sol[:3])) < 1e-3:
                converged = True
                try:
                    Q_mat = np.linalg.inv(H.T @ H)
                    pdop = math.sqrt(max(0.0, float(Q_mat[0, 0] + Q_mat[1, 1] + Q_mat[2, 2])))
                except np.linalg.LinAlgError:
                    pdop = 99.9
                break

        if converged or n_used >= 4:
            solved.append({
                "epoch": ep["epoch_str"],
                "marker_name": marker_name,
                "x": xr,
                "y": yr,
                "z": zr,
                "num_sats": n_used,
                "pdop": pdop,
            })

        if feedback is not None and total > 0 and idx_ep % 20 == 0:
            feedback.setProgress(int((idx_ep + 1) * 80 / total))

    return solved


def parse_rinex_coordinates(rinex_path):
    """Parse APPROX POSITION XYZ records (header and inline kinematic blocks) from RINEX v2/v3/v4."""
    records = []
    rinex_version = ""
    marker_name = ""
    receiver_type = ""
    antenna_type = ""
    ant_dh, ant_de, ant_dn = 0.0, 0.0, 0.0
    current_epoch = "HEADER"

    rnx3_epoch_re = re.compile(r"^>\s*(\d{4})\s+(\d{1,2})\s+(\d{1,2})\s+(\d{1,2})\s+(\d{1,2})\s+([\d.]+)")
    rnx2_epoch_re = re.compile(r"^\s(\d{2})\s+(\d{1,2})\s+(\d{1,2})\s+(\d{1,2})\s+(\d{1,2})\s+([\d.]+)\s+[0-9]")

    with open(rinex_path, "r", encoding="utf-8", errors="replace") as f:
        for line_no, raw_line in enumerate(f, start=1):
            line = raw_line.rstrip("\r\n")

            m3 = rnx3_epoch_re.match(line)
            if m3:
                yr, mo, dy, hr, mn, sc = m3.groups()
                current_epoch = f"{int(yr):04d}-{int(mo):02d}-{int(dy):02d} {int(hr):02d}:{int(mn):02d}:{float(sc):06.3f}"
                continue

            if "RINEX VERSION / TYPE" in line:
                rinex_version = line.split("RINEX VERSION / TYPE")[0][:20].strip()
            elif "MARKER NAME" in line:
                marker_name = line.split("MARKER NAME")[0].strip()
            elif "REC # / TYPE / VERS" in line:
                receiver_type = line.split("REC # / TYPE / VERS")[0].strip()
            elif "ANT # / TYPE" in line:
                antenna_type = line.split("ANT # / TYPE")[0].strip()
            elif "ANTENNA: DELTA H/E/N" in line:
                parts = line.split("ANTENNA: DELTA H/E/N")[0].split()
                if len(parts) >= 3:
                    try:
                        ant_dh = float(parts[0])
                        ant_de = float(parts[1])
                        ant_dn = float(parts[2])
                    except ValueError:
                        pass
            elif "APPROX POSITION XYZ" in line:
                parts = line.split("APPROX POSITION XYZ")[0].split()
                if len(parts) >= 3:
                    try:
                        x = float(parts[0])
                        y = float(parts[1])
                        z = float(parts[2])
                        records.append({
                            "epoch": current_epoch,
                            "line_no": line_no,
                            "rinex_version": rinex_version,
                            "marker_name": marker_name,
                            "receiver_type": receiver_type,
                            "antenna_type": antenna_type,
                            "ant_dh": ant_dh,
                            "ant_de": ant_de,
                            "ant_dn": ant_dn,
                            "x": x,
                            "y": y,
                            "z": z,
                            "num_sats": 0,
                            "pdop": 0.0,
                        })
                    except ValueError:
                        continue
            elif len(line) >= 26:
                m2 = rnx2_epoch_re.match(line)
                if m2:
                    yy, mo, dy, hr, mn, sc = m2.groups()
                    yr = 2000 + int(yy) if int(yy) < 80 else 1900 + int(yy)
                    current_epoch = f"{yr:04d}-{int(mo):02d}-{int(dy):02d} {int(hr):02d}:{int(mn):02d}:{float(sc):06.3f}"

    return records


def apply_logwin_clamp(values, window_size=15, c_scale=1.5, alpha_log=0.15, x_min=2.0):
    arr = np.asarray(values, dtype=float)
    n = len(arr)
    filtered = np.empty(n, dtype=float)
    lower_bound = np.empty(n, dtype=float)
    upper_bound = np.empty(n, dtype=float)
    clamped_flags = np.zeros(n, dtype=int)

    for i in range(n):
        start = max(0, i - window_size + 1)
        win = arr[start:i + 1]
        valid = win[~np.isnan(win)]
        b_kal = float(np.median(valid)) if len(valid) > 0 else (float(arr[i]) if not math.isnan(arr[i]) else 0.0)
        mad = float(np.median(np.abs(valid - b_kal))) if len(valid) > 0 else 0.0
        s_kal = 1.4826 * mad
        x_val = max(float(x_min), float(i + 2))
        delta_x = c_scale * (x_val ** -0.5)
        d_log = 1.0 / (1.0 + alpha_log * math.log(1.0 + float(i + 1)))
        base_half = max(0.02, s_kal + 0.05 * delta_x)
        half_width = max(1e-6, base_half * d_log)
        lo = b_kal - half_width
        hi = b_kal + half_width
        lower_bound[i] = lo
        upper_bound[i] = hi

        val = float(arr[i])
        if math.isnan(val):
            filtered[i] = b_kal
            clamped_flags[i] = 1
        elif val < lo:
            filtered[i] = lo
            clamped_flags[i] = 1
        elif val > hi:
            filtered[i] = hi
            clamped_flags[i] = 1
        else:
            filtered[i] = val
            clamped_flags[i] = 0

    return filtered, lower_bound, upper_bound, clamped_flags


class LogWinVectorFilterAlgorithm(QgsProcessingAlgorithm):
    INPUT = "INPUT"
    VALUE_FIELD = "VALUE_FIELD"
    WINDOW_SIZE = "WINDOW_SIZE"
    C_SCALE = "C_SCALE"
    ALPHA_LOG = "ALPHA_LOG"
    OUTPUT = "OUTPUT"

    def initAlgorithm(self, config=None):
        self.addParameter(
            QgsProcessingParameterFeatureSource(
                self.INPUT,
                "GNSS point or attribute layer",
                [QgsProcessing.TypeVectorAnyGeometry],
            )
        )
        self.addParameter(
            QgsProcessingParameterField(
                self.VALUE_FIELD,
                "Numeric field to filter (e.g., dE, dN, dU, phase_res)",
                parentLayerParameterName=self.INPUT,
                type=QgsProcessingParameterField.Numeric,
            )
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                self.WINDOW_SIZE,
                "LogWin window size (epochs)",
                type=QgsProcessingParameterNumber.Integer,
                defaultValue=15,
                minValue=2,
            )
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                self.C_SCALE,
                "Critical scale factor c (x >= 2)",
                type=QgsProcessingParameterNumber.Double,
                defaultValue=1.5,
                minValue=0.0,
            )
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                self.ALPHA_LOG,
                "Logarithmic damping alpha_log",
                type=QgsProcessingParameterNumber.Double,
                defaultValue=0.15,
                minValue=0.0,
            )
        )
        self.addParameter(
            QgsProcessingParameterFeatureSink(
                self.OUTPUT,
                "LogWin filtered layer",
            )
        )

    def processAlgorithm(self, parameters, context, feedback):
        source = self.parameterAsSource(parameters, self.INPUT, context)
        field_name = self.parameterAsString(parameters, self.VALUE_FIELD, context)
        win_size = self.parameterAsInt(parameters, self.WINDOW_SIZE, context)
        c_scale = self.parameterAsDouble(parameters, self.C_SCALE, context)
        alpha_log = self.parameterAsDouble(parameters, self.ALPHA_LOG, context)

        features = list(source.getFeatures())
        raw_vals = []
        for feat in features:
            v = feat[field_name]
            try:
                raw_vals.append(float(v) if v is not None else float("nan"))
            except (TypeError, ValueError):
                raw_vals.append(float("nan"))

        filt_vals, lo_vals, hi_vals, clamp_flags = apply_logwin_clamp(
            raw_vals,
            window_size=win_size,
            c_scale=c_scale,
            alpha_log=alpha_log,
        )

        out_fields = QgsFields(source.fields())
        out_fields.append(QgsField("lw_filt", QVariant.Double))
        out_fields.append(QgsField("lw_low", QVariant.Double))
        out_fields.append(QgsField("lw_high", QVariant.Double))
        out_fields.append(QgsField("is_clamped", QVariant.Int))

        (sink, dest_id) = self.parameterAsSink(
            parameters,
            self.OUTPUT,
            context,
            out_fields,
            source.wkbType(),
            source.sourceCrs(),
        )

        total = len(features)
        for idx, feat in enumerate(features):
            if feedback.isCanceled():
                break
            out_feat = QgsFeature(out_fields)
            out_feat.setGeometry(feat.geometry())
            attrs = list(feat.attributes()) + [
                float(filt_vals[idx]),
                float(lo_vals[idx]),
                float(hi_vals[idx]),
                int(clamp_flags[idx]),
            ]
            out_feat.setAttributes(attrs)
            sink.addFeature(out_feat)
            if total > 0:
                feedback.setProgress(int((idx + 1) * 100 / total))

        return {self.OUTPUT: dest_id}

    def name(self):
        return "logwin_vector_filter"

    def displayName(self):
        return "B_kal + S_kal LogWin Vector Filter"

    def group(self):
        return "GNSS Filtering"

    def groupId(self):
        return "gnss_filtering"

    def createInstance(self):
        return LogWinVectorFilterAlgorithm()


class LogWinCsvFilterAlgorithm(QgsProcessingAlgorithm):
    INPUT_CSV = "INPUT_CSV"
    VALUE_COLUMN = "VALUE_COLUMN"
    EAST_COLUMN = "EAST_COLUMN"
    NORTH_COLUMN = "NORTH_COLUMN"
    CRS = "CRS"
    WINDOW_SIZE = "WINDOW_SIZE"
    C_SCALE = "C_SCALE"
    ALPHA_LOG = "ALPHA_LOG"
    OUTPUT_CSV = "OUTPUT_CSV"
    OUTPUT_LAYER = "OUTPUT_LAYER"

    def initAlgorithm(self, config=None):
        self.addParameter(
            QgsProcessingParameterFile(
                self.INPUT_CSV,
                "Input GNSS epoch CSV file",
                fileFilter="CSV files (*.csv);;All files (*.*)",
            )
        )
        self.addParameter(
            QgsProcessingParameterString(
                self.VALUE_COLUMN,
                "Column to filter (if empty, uses first numeric column)",
                optional=True,
            )
        )
        self.addParameter(
            QgsProcessingParameterString(
                self.EAST_COLUMN,
                "Optional Easting / Lon / X coordinate column",
                optional=True,
            )
        )
        self.addParameter(
            QgsProcessingParameterString(
                self.NORTH_COLUMN,
                "Optional Northing / Lat / Y coordinate column",
                optional=True,
            )
        )
        self.addParameter(
            QgsProcessingParameterCrs(
                self.CRS,
                "Coordinate Reference System for point layer",
                defaultValue="EPSG:4326",
                optional=True,
            )
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                self.WINDOW_SIZE,
                "LogWin window size (epochs)",
                type=QgsProcessingParameterNumber.Integer,
                defaultValue=15,
                minValue=2,
            )
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                self.C_SCALE,
                "Critical scale factor c (x >= 2)",
                type=QgsProcessingParameterNumber.Double,
                defaultValue=1.5,
                minValue=0.0,
            )
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                self.ALPHA_LOG,
                "Logarithmic damping alpha_log",
                type=QgsProcessingParameterNumber.Double,
                defaultValue=0.15,
                minValue=0.0,
            )
        )
        self.addParameter(
            QgsProcessingParameterFileDestination(
                self.OUTPUT_CSV,
                "Filtered CSV output",
                fileFilter="CSV files (*.csv)",
            )
        )
        self.addParameter(
            QgsProcessingParameterFeatureSink(
                self.OUTPUT_LAYER,
                "Filtered GNSS point layer",
                optional=True,
            )
        )

    @staticmethod
    def _detect_coord_columns(fieldnames):
        lower_map = {c.lower(): c for c in fieldnames}
        candidates = [
            ("lon", "lat"),
            ("longitude", "latitude"),
            ("e", "n"),
            ("east", "north"),
            ("easting", "northing"),
            ("x", "y"),
        ]
        for x_key, y_key in candidates:
            if x_key in lower_map and y_key in lower_map:
                return lower_map[x_key], lower_map[y_key]
        return "", ""

    def processAlgorithm(self, parameters, context, feedback):
        csv_path = self.parameterAsFile(parameters, self.INPUT_CSV, context)
        val_col = self.parameterAsString(parameters, self.VALUE_COLUMN, context).strip()
        east_col = self.parameterAsString(parameters, self.EAST_COLUMN, context).strip()
        north_col = self.parameterAsString(parameters, self.NORTH_COLUMN, context).strip()
        crs = self.parameterAsCrs(parameters, self.CRS, context)
        if not crs.isValid():
            crs = QgsCoordinateReferenceSystem("EPSG:4326")
        win_size = self.parameterAsInt(parameters, self.WINDOW_SIZE, context)
        c_scale = self.parameterAsDouble(parameters, self.C_SCALE, context)
        alpha_log = self.parameterAsDouble(parameters, self.ALPHA_LOG, context)
        out_csv = self.parameterAsFileOutput(parameters, self.OUTPUT_CSV, context)

        with open(csv_path, "r", encoding="utf-8", newline="") as f:
            reader = csv.DictReader(f)
            fieldnames = list(reader.fieldnames or [])
            rows = list(reader)

        if not val_col and rows:
            for col in fieldnames:
                try:
                    float(rows[0][col])
                    val_col = col
                    break
                except (IndexError, TypeError, ValueError):
                    continue

        if not east_col or not north_col:
            auto_e, auto_n = self._detect_coord_columns(fieldnames)
            east_col = east_col or auto_e
            north_col = north_col or auto_n

        raw_vals = []
        for r in rows:
            try:
                raw_vals.append(float(r.get(val_col, "nan")))
            except (TypeError, ValueError):
                raw_vals.append(float("nan"))

        filt_vals, lo_vals, hi_vals, clamp_flags = apply_logwin_clamp(
            raw_vals,
            window_size=win_size,
            c_scale=c_scale,
            alpha_log=alpha_log,
        )

        out_cols = fieldnames + ["lw_filt", "lw_low", "lw_high", "is_clamped"]
        os.makedirs(os.path.dirname(os.path.abspath(out_csv)), exist_ok=True)
        with open(out_csv, "w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=out_cols)
            writer.writeheader()
            for i, r in enumerate(rows):
                out_row = dict(r)
                out_row["lw_filt"] = f"{filt_vals[i]:.8f}"
                out_row["lw_low"] = f"{lo_vals[i]:.8f}"
                out_row["lw_high"] = f"{hi_vals[i]:.8f}"
                out_row["is_clamped"] = int(clamp_flags[i])
                writer.writerow(out_row)

        results = {self.OUTPUT_CSV: out_csv}

        if east_col and north_col and east_col in fieldnames and north_col in fieldnames:
            pt_fields = QgsFields()
            for col in fieldnames:
                pt_fields.append(QgsField(col, QVariant.String))
            pt_fields.append(QgsField("lw_filt", QVariant.Double))
            pt_fields.append(QgsField("lw_low", QVariant.Double))
            pt_fields.append(QgsField("lw_high", QVariant.Double))
            pt_fields.append(QgsField("is_clamped", QVariant.Int))

            (sink, dest_id) = self.parameterAsSink(
                parameters,
                self.OUTPUT_LAYER,
                context,
                pt_fields,
                QgsWkbTypes.Point,
                crs,
            )
            if sink is not None:
                for i, r in enumerate(rows):
                    try:
                        ex = float(r[east_col])
                        ny = float(r[north_col])
                    except (TypeError, ValueError):
                        continue
                    feat = QgsFeature(pt_fields)
                    feat.setGeometry(QgsGeometry.fromPointXY(QgsPointXY(ex, ny)))
                    attrs = [str(r.get(c, "")) for c in fieldnames] + [
                        float(filt_vals[i]),
                        float(lo_vals[i]),
                        float(hi_vals[i]),
                        int(clamp_flags[i]),
                    ]
                    feat.setAttributes(attrs)
                    sink.addFeature(feat)
                results[self.OUTPUT_LAYER] = dest_id

        return results

    def name(self):
        return "logwin_csv_filter"

    def displayName(self):
        return "B_kal + S_kal LogWin CSV Filter"

    def group(self):
        return "GNSS Filtering"

    def groupId(self):
        return "gnss_filtering"

    def createInstance(self):
        return LogWinCsvFilterAlgorithm()


class LogWinRinexFilterAlgorithm(QgsProcessingAlgorithm):
    INPUT_RINEX = "INPUT_RINEX"
    INPUT_NAV = "INPUT_NAV"
    TARGET_AXIS = "TARGET_AXIS"
    ELEV_MASK = "ELEV_MASK"
    WINDOW_SIZE = "WINDOW_SIZE"
    C_SCALE = "C_SCALE"
    ALPHA_LOG = "ALPHA_LOG"
    OUTPUT_LAYER = "OUTPUT_LAYER"

    AXIS_OPTIONS = ["dE (East m)", "dN (North m)", "dU (Up m)", "X (ECEF m)", "Y (ECEF m)", "Z (ECEF m)"]

    def initAlgorithm(self, config=None):
        self.addParameter(
            QgsProcessingParameterFile(
                self.INPUT_RINEX,
                "Input RINEX Observation file (.obs, .rnx, .26o, ...)",
                fileFilter="RINEX files (*.obs *.rnx *.o *.*o);;All files (*.*)",
            )
        )
        self.addParameter(
            QgsProcessingParameterFile(
                self.INPUT_NAV,
                "Optional RINEX Navigation file (.nav, .26n, brdc...) for epoch-by-epoch SPP",
                fileFilter="RINEX Nav files (*.nav *.n *.*n *.rnx);;All files (*.*)",
                optional=True,
            )
        )
        self.addParameter(
            QgsProcessingParameterEnum(
                self.TARGET_AXIS,
                "Coordinate component to monitor with LogWin",
                options=self.AXIS_OPTIONS,
                defaultValue=0,
            )
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                self.ELEV_MASK,
                "Elevation mask (degrees, used when NAV file is provided)",
                type=QgsProcessingParameterNumber.Double,
                defaultValue=10.0,
                minValue=0.0,
                maxValue=45.0,
            )
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                self.WINDOW_SIZE,
                "LogWin window size (epochs)",
                type=QgsProcessingParameterNumber.Integer,
                defaultValue=15,
                minValue=2,
            )
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                self.C_SCALE,
                "Critical scale factor c (x >= 2)",
                type=QgsProcessingParameterNumber.Double,
                defaultValue=1.5,
                minValue=0.0,
            )
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                self.ALPHA_LOG,
                "Logarithmic damping alpha_log",
                type=QgsProcessingParameterNumber.Double,
                defaultValue=0.15,
                minValue=0.0,
            )
        )
        self.addParameter(
            QgsProcessingParameterFeatureSink(
                self.OUTPUT_LAYER,
                "RINEX coordinate point layer (WGS84)",
            )
        )

    def processAlgorithm(self, parameters, context, feedback):
        rinex_path = self.parameterAsFile(parameters, self.INPUT_RINEX, context)
        nav_path = self.parameterAsFile(parameters, self.INPUT_NAV, context)
        axis_idx = self.parameterAsEnum(parameters, self.TARGET_AXIS, context)
        elev_mask = self.parameterAsDouble(parameters, self.ELEV_MASK, context)
        win_size = self.parameterAsInt(parameters, self.WINDOW_SIZE, context)
        c_scale = self.parameterAsDouble(parameters, self.C_SCALE, context)
        alpha_log = self.parameterAsDouble(parameters, self.ALPHA_LOG, context)

        if nav_path and os.path.isfile(nav_path):
            records = solve_spp_epochs(rinex_path, nav_path, elev_mask_deg=elev_mask, feedback=feedback)
            if not records:
                raise QgsProcessingException(
                    "Could not compute epoch-by-epoch SPP solutions from the provided OBS and NAV files. "
                    "Please verify that both files contain matching GPS observation and broadcast ephemeris data."
                )
        else:
            records = parse_rinex_coordinates(rinex_path)
            if not records:
                raise QgsProcessingException(
                    "No 'APPROX POSITION XYZ' coordinate record was found in the RINEX file. "
                    "For epoch-by-epoch positioning, also provide a matching .nav/.26n file in 'Optional RINEX Navigation file'."
                )

        x0 = float(np.median([r["x"] for r in records]))
        y0 = float(np.median([r["y"] for r in records]))
        z0 = float(np.median([r["z"] for r in records]))

        de_list, dn_list, du_list = [], [], []
        for r in records:
            de, dn, du = ecef_to_enu(r["x"], r["y"], r["z"], x0, y0, z0)
            de_list.append(de)
            dn_list.append(dn)
            du_list.append(du)

        de_filt, de_lo, de_hi, de_clamp = apply_logwin_clamp(de_list, win_size, c_scale, alpha_log)
        dn_filt, dn_lo, dn_hi, dn_clamp = apply_logwin_clamp(dn_list, win_size, c_scale, alpha_log)
        du_filt, du_lo, du_hi, du_clamp = apply_logwin_clamp(du_list, win_size, c_scale, alpha_log)

        x_filt, x_lo, x_hi, x_clamp = apply_logwin_clamp([r["x"] for r in records], win_size, c_scale, alpha_log)
        y_filt, y_lo, y_hi, y_clamp = apply_logwin_clamp([r["y"] for r in records], win_size, c_scale, alpha_log)
        z_filt, z_lo, z_hi, z_clamp = apply_logwin_clamp([r["z"] for r in records], win_size, c_scale, alpha_log)

        axis_series = [
            (de_filt, de_lo, de_hi, de_clamp),
            (dn_filt, dn_lo, dn_hi, dn_clamp),
            (du_filt, du_lo, du_hi, du_clamp),
            (x_filt, x_lo, x_hi, x_clamp),
            (y_filt, y_lo, y_hi, y_clamp),
            (z_filt, z_lo, z_hi, z_clamp),
        ]
        sel_filt, sel_lo, sel_hi, sel_clamp = axis_series[axis_idx]

        out_fields = QgsFields()
        out_fields.append(QgsField("epoch", QVariant.String))
        out_fields.append(QgsField("marker", QVariant.String))
        out_fields.append(QgsField("num_sats", QVariant.Int))
        out_fields.append(QgsField("pdop", QVariant.Double))
        out_fields.append(QgsField("ecef_x", QVariant.Double))
        out_fields.append(QgsField("ecef_y", QVariant.Double))
        out_fields.append(QgsField("ecef_z", QVariant.Double))
        out_fields.append(QgsField("lat_raw", QVariant.Double))
        out_fields.append(QgsField("lon_raw", QVariant.Double))
        out_fields.append(QgsField("h_raw", QVariant.Double))
        out_fields.append(QgsField("lat_filt", QVariant.Double))
        out_fields.append(QgsField("lon_filt", QVariant.Double))
        out_fields.append(QgsField("h_filt", QVariant.Double))
        out_fields.append(QgsField("dE", QVariant.Double))
        out_fields.append(QgsField("dN", QVariant.Double))
        out_fields.append(QgsField("dU", QVariant.Double))
        out_fields.append(QgsField("lw_filt", QVariant.Double))
        out_fields.append(QgsField("lw_low", QVariant.Double))
        out_fields.append(QgsField("lw_high", QVariant.Double))
        out_fields.append(QgsField("is_clamped", QVariant.Int))

        crs_wgs84 = QgsCoordinateReferenceSystem("EPSG:4326")
        (sink, dest_id) = self.parameterAsSink(
            parameters,
            self.OUTPUT_LAYER,
            context,
            out_fields,
            QgsWkbTypes.Point,
            crs_wgs84,
        )

        total = len(records)
        for i, r in enumerate(records):
            if feedback.isCanceled():
                break
            lat_raw, lon_raw, h_raw = ecef_to_geodetic(r["x"], r["y"], r["z"])
            xf, yf, zf = enu_to_ecef(de_filt[i], dn_filt[i], du_filt[i], x0, y0, z0)
            lat_f, lon_f, h_f = ecef_to_geodetic(xf, yf, zf)

            feat = QgsFeature(out_fields)
            feat.setGeometry(QgsGeometry.fromPointXY(QgsPointXY(lon_f, lat_f)))
            feat.setAttributes([
                r["epoch"],
                r["marker_name"],
                int(r.get("num_sats", 0)),
                float(r.get("pdop", 0.0)),
                float(r["x"]),
                float(r["y"]),
                float(r["z"]),
                float(lat_raw),
                float(lon_raw),
                float(h_raw),
                float(lat_f),
                float(lon_f),
                float(h_f),
                float(de_list[i]),
                float(dn_list[i]),
                float(du_list[i]),
                float(sel_filt[i]),
                float(sel_lo[i]),
                float(sel_hi[i]),
                int(sel_clamp[i]),
            ])
            sink.addFeature(feat)
            if total > 0:
                feedback.setProgress(80 + int((i + 1) * 20 / total))

        if total > 1:
            de_arr = np.asarray(de_list, dtype=float)
            dn_arr = np.asarray(dn_list, dtype=float)
            du_arr = np.asarray(du_list, dtype=float)
            raw_3d = float(np.sqrt(np.mean(de_arr ** 2 + dn_arr ** 2 + du_arr ** 2)))
            flt_3d = float(np.sqrt(np.mean(de_filt ** 2 + dn_filt ** 2 + du_filt ** 2)))
            raw_std = float(np.sqrt(np.var(de_arr, ddof=1) + np.var(dn_arr, ddof=1) + np.var(du_arr, ddof=1)))
            flt_std = float(np.sqrt(np.var(de_filt, ddof=1) + np.var(dn_filt, ddof=1) + np.var(du_filt, ddof=1)))
            raw_bias = float(np.sqrt(np.mean(de_arr) ** 2 + np.mean(dn_arr) ** 2 + np.mean(du_arr) ** 2))
            flt_bias = float(np.sqrt(np.mean(de_filt) ** 2 + np.mean(dn_filt) ** 2 + np.mean(du_filt) ** 2))
            feedback.pushInfo(
                f"RINEX {total} epochs | Accuracy (3D RMSE vs Ref): Raw={raw_3d:.3f} m, LogWin={flt_3d:.3f} m"
            )
            feedback.pushInfo(
                f"Precision (3D STD): Raw={raw_std:.3f} m, LogWin={flt_std:.3f} m | Bias: Raw={raw_bias:.3f} m, LogWin={flt_bias:.3f} m"
            )
        return {self.OUTPUT_LAYER: dest_id}

    def name(self):
        return "logwin_rinex_filter"

    def displayName(self):
        return "B_kal + S_kal LogWin RINEX to Points"

    def group(self):
        return "GNSS Filtering"

    def groupId(self):
        return "gnss_filtering"

    def createInstance(self):
        return LogWinRinexFilterAlgorithm()

# -*- coding: utf-8 -*-
import os
import re
import numpy as np
from qgis.core import (
    QgsProcessing,
    QgsProcessingAlgorithm,
    QgsProcessingException,
    QgsProcessingParameterFile,
    QgsProcessingParameterNumber,
    QgsProcessingParameterFeatureSink,
    QgsFeature,
    QgsFields,
    QgsField,
    QgsGeometry,
    QgsPointXY,
    QgsWkbTypes,
    QgsCoordinateReferenceSystem,
)
from qgis.PyQt.QtCore import QVariant

C = 299792458.0
OMEGA_E = 7.2921151467e-5
BAD_CLK_M = 2.9e8
F1 = 1575.42e6
F2 = 1227.60e6
LAM1 = C / F1
LAM2 = C / F2
A_IF = (F1 ** 2) / (F1 ** 2 - F2 ** 2)
B_IF = -(F2 ** 2) / (F1 ** 2 - F2 ** 2)


def _ecef_to_geodetic(x, y, z):
    a = 6378137.0
    f = 1.0 / 298.257223563
    e2 = f * (2.0 - f)
    b = a * (1.0 - f)
    ep2 = (a * a - b * b) / (b * b)
    p = np.hypot(x, y)
    if p < 1e-6:
        lat = 90.0 if z >= 0 else -90.0
        return lat, 0.0, abs(z) - b
    th = np.arctan2(a * z, b * p)
    lon = np.arctan2(y, x)
    lat = np.arctan2(z + ep2 * b * np.sin(th) ** 3, p - e2 * a * np.cos(th) ** 3)
    sin_lat = np.sin(lat)
    N = a / np.sqrt(1.0 - e2 * sin_lat ** 2)
    h = p / np.cos(lat) - N
    return float(np.degrees(lat)), float(np.degrees(lon)), float(h)


def _enu_matrix(lat_deg, lon_deg):
    la, lo = np.radians(lat_deg), np.radians(lon_deg)
    e = np.array([-np.sin(lo), np.cos(lo), 0.0])
    n = np.array([-np.sin(la) * np.cos(lo), -np.sin(la) * np.sin(lo), np.cos(la)])
    u = np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
    return np.vstack([e, n, u])


def _saastamoinen_m(lat_deg, h_m, el_deg):
    el = max(float(el_deg), 1.0)
    z = np.radians(90.0 - el)
    h_km = max(float(h_m), 0.0) / 1000.0
    p = 1013.25 * ((1.0 - 0.0226 * h_km) ** 5.225)
    t_k = 291.15 - 6.5 * h_km
    e_hpa = 6.108 * np.exp((17.27 * (t_k - 273.15)) / (t_k - 35.85)) * 0.5
    zhd = 0.0022768 * p / (1.0 - 0.00266 * np.cos(np.radians(2.0 * lat_deg)) - 0.00028 * h_km)
    zwd = 0.002277 * (1255.0 / t_k + 0.05) * e_hpa
    return float((zhd + zwd) / max(np.cos(z), 0.05))


def _trop_mf(el_deg):
    el = np.radians(max(float(el_deg), 1.0))
    return float(1.0 / (np.sin(el) + 0.00143 / (np.tan(el) + 0.0445)))


def _sat_az_el(rx_xyz, sat_xyz, lat_deg, lon_deg):
    enu = _enu_matrix(lat_deg, lon_deg) @ (sat_xyz - rx_xyz)
    horiz = np.hypot(enu[0], enu[1])
    el = float(np.degrees(np.arctan2(enu[2], max(horiz, 1e-9))))
    az = float(np.degrees(np.arctan2(enu[0], enu[1])) % 360.0)
    return az, el


def parse_sp3_gps(sp3_paths):
    raw = {}
    for p in sp3_paths:
        cur_sod = None
        with open(p, "r", errors="ignore") as f:
            for line in f:
                if line.startswith("*  "):
                    tok = line[3:].split()
                    if len(tok) >= 6:
                        cur_sod = int(tok[3]) * 3600 + int(tok[4]) * 60 + float(tok[5])
                elif line.startswith("PG") and cur_sod is not None:
                    prn = line[1:4]
                    parts = line[4:].split()
                    if len(parts) >= 3:
                        try:
                            x = float(parts[0]) * 1000.0
                            y = float(parts[1]) * 1000.0
                            z = float(parts[2]) * 1000.0
                            clk_us = float(parts[3]) if len(parts) >= 4 else 0.0
                            clk_m = (clk_us * 1e-6 * C) if abs(clk_us) < 900000.0 else 1e9
                            raw.setdefault(prn, []).append((cur_sod, x, y, z, clk_m))
                        except ValueError:
                            pass
    out = {}
    for prn, rows in raw.items():
        rows.sort(key=lambda r: r[0])
        arr = np.array(rows, dtype=np.float64)
        out[prn] = (arr[:, 0], arr[:, 1:4], arr[:, 4])
    return out


def _lagrange_vec(tn, yn, t):
    out = np.zeros(3, dtype=np.float64)
    for k in range(len(tn)):
        num = 1.0
        den = 1.0
        for m in range(len(tn)):
            if m != k:
                d = tn[k] - tn[m]
                if abs(d) < 1e-12:
                    return yn[k].copy()
                num *= (t - tn[m])
                den *= d
        out += (num / den) * yn[k]
    return out


def interp_sp3_pos_clk(sat_tuple, t, order=10):
    ts, xyz, clk = sat_tuple
    n, npts = len(ts), order + 1
    if n < npts or t < ts[0] - 120.0 or t > ts[-1] + 120.0:
        return None, None
    i = int(np.searchsorted(ts, t))
    i0 = min(max(i - npts // 2, 0), n - npts)
    sl = slice(i0, i0 + npts)
    xs = xyz[sl]
    if np.any(np.all(xs == 0.0, axis=1)) or not np.all(np.isfinite(xs)):
        return None, None
    pos = _lagrange_vec(ts[sl] - ts[i0], xs, t - ts[i0])
    j = min(max(i - 1, 0), n - 2)
    c0, c1 = clk[j], clk[j + 1]
    if abs(c0) >= BAD_CLK_M or abs(c1) >= BAD_CLK_M:
        return None, None
    a = (t - ts[j]) / (ts[j + 1] - ts[j])
    return pos, (1.0 - a) * c0 + a * c1


def parse_rinex3_gps_if(obs_path, max_epochs=240):
    marker = os.path.splitext(os.path.basename(obs_path))[0][:9].upper()
    approx = np.zeros(3, dtype=np.float64)
    obs_map_g = []
    in_header = True
    epochs = []
    cur_ep = None

    with open(obs_path, "r", errors="ignore") as f:
        for line in f:
            if in_header:
                if "MARKER NAME" in line:
                    m_str = line[:60].strip()
                    if m_str:
                        marker = m_str.split()[0].upper()
                elif "APPROX POSITION XYZ" in line:
                    vals = line[:60].split()
                    if len(vals) >= 3:
                        try:
                            approx = np.array([float(vals[0]), float(vals[1]), float(vals[2])], dtype=np.float64)
                        except ValueError:
                            pass
                elif "SYS / # / OBS TYPES" in line:
                    if line.startswith("G"):
                        toks = line[:60].split()
                        try:
                            cnt = int(toks[1])
                            obs_map_g = toks[2 : 2 + cnt]
                        except (IndexError, ValueError):
                            pass
                elif "END OF HEADER" in line:
                    in_header = False
                continue

            if line.startswith(">"):
                if cur_ep is not None:
                    epochs.append(cur_ep)
                    if len(epochs) >= max_epochs:
                        break
                toks = line[1:].split()
                if len(toks) < 6:
                    cur_ep = None
                    continue
                sod = int(toks[3]) * 3600 + int(toks[4]) * 60 + float(toks[5])
                t_rel = sod if not epochs else (sod - epochs[0]["sod"])
                cur_ep = {"sod": sod, "t": float(t_rel), "obs": {}}
            elif cur_ep is not None and line.startswith("G") and obs_map_g:
                prn = line[:3].strip()
                payload = line[3:]
                vals = {}
                for idx, code in enumerate(obs_map_g):
                    start = idx * 16
                    chunk = payload[start : start + 14].strip()
                    if chunk:
                        try:
                            vals[code] = float(chunk)
                        except ValueError:
                            pass
                if "C1C" in vals and "C2W" in vals and "L1C" in vals and "L2W" in vals:
                    p_if = A_IF * vals["C1C"] + B_IF * vals["C2W"]
                    l_if = A_IF * (vals["L1C"] * LAM1) + B_IF * (vals["L2W"] * LAM2)
                    cur_ep["obs"][prn] = (p_if, l_if)

    if cur_ep is not None and len(epochs) < max_epochs:
        epochs.append(cur_ep)
    return marker, approx, epochs


def lookup_ref_xyz_from_file(ref_path, marker_name):
    if not ref_path or not os.path.isfile(ref_path):
        return None
    key = (marker_name or "").upper()
    short_key = key[:4]
    with open(ref_path, "r", errors="ignore") as f:
        for line in f:
            up = line.upper()
            if (key and key in up) or (short_key and short_key in up):
                nums = []
                for m in re.finditer(r"[-+]?\d+\.\d{2,}", line):
                    v = float(m.group(0))
                    if 5e5 < abs(v) < 7e6:
                        nums.append(v)
                if len(nums) >= 3:
                    return np.array(nums[:3], dtype=np.float64)
    return None


class Sp3IfPppAlgorithm(QgsProcessingAlgorithm):
    INPUT_RINEX = "INPUT_RINEX"
    INPUT_SP3 = "INPUT_SP3"
    MAX_EPOCHS = "MAX_EPOCHS"
    ELEV_MASK = "ELEV_MASK"
    REF_X = "REF_X"
    REF_Y = "REF_Y"
    REF_Z = "REF_Z"
    REF_FILE = "REF_FILE"
    OUTPUT_LAYER = "OUTPUT_LAYER"

    def initAlgorithm(self, config=None):
        self.addParameter(
            QgsProcessingParameterFile(
                self.INPUT_RINEX,
                "Input RINEX 3 Observation file (.rnx, .obs, .o)",
                fileFilter="RINEX files (*.rnx *.obs *.o *.*o);;All files (*.*)",
            )
        )
        self.addParameter(
            QgsProcessingParameterFile(
                self.INPUT_SP3,
                "Input IGS SP3 Orbit/Clock file (.SP3, .sp3)",
                fileFilter="SP3 files (*.SP3 *.sp3);;All files (*.*)",
            )
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                self.MAX_EPOCHS,
                "Maximum epochs to process",
                type=QgsProcessingParameterNumber.Integer,
                defaultValue=240,
                minValue=10,
                maxValue=10000,
            )
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                self.ELEV_MASK,
                "Elevation mask (degrees)",
                type=QgsProcessingParameterNumber.Double,
                defaultValue=15.0,
                minValue=0.0,
                maxValue=60.0,
            )
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                self.REF_X,
                "Optional Official Reference X (ECEF m)",
                type=QgsProcessingParameterNumber.Double,
                optional=True,
            )
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                self.REF_Y,
                "Optional Official Reference Y (ECEF m)",
                type=QgsProcessingParameterNumber.Double,
                optional=True,
            )
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                self.REF_Z,
                "Optional Official Reference Z (ECEF m)",
                type=QgsProcessingParameterNumber.Double,
                optional=True,
            )
        )
        self.addParameter(
            QgsProcessingParameterFile(
                self.REF_FILE,
                "Optional Reference file (.snx, .crd, .ssc, .xyz, .txt)",
                fileFilter="Reference files (*.snx *.crd *.ssc *.xyz *.txt);;All files (*.*)",
                optional=True,
            )
        )
        self.addParameter(
            QgsProcessingParameterFeatureSink(
                self.OUTPUT_LAYER,
                "SP3 IF PPP static solution layer (WGS84)",
            )
        )

    def processAlgorithm(self, parameters, context, feedback):
        rinex_path = self.parameterAsFile(parameters, self.INPUT_RINEX, context)
        sp3_path = self.parameterAsFile(parameters, self.INPUT_SP3, context)
        max_epochs = self.parameterAsInt(parameters, self.MAX_EPOCHS, context)
        elev_mask = self.parameterAsDouble(parameters, self.ELEV_MASK, context)
        ref_file = self.parameterAsFile(parameters, self.REF_FILE, context)

        marker, approx_xyz, epochs = parse_rinex3_gps_if(rinex_path, max_epochs=max_epochs)
        if not epochs or np.linalg.norm(approx_xyz) < 1e5:
            raise QgsProcessingException("Could not parse RINEX 3 observations or valid APPROX POSITION XYZ.")

        sp3_data = parse_sp3_gps([sp3_path])
        if not sp3_data:
            raise QgsProcessingException("Could not parse GPS satellite orbits/clocks from SP3 file.")

        lat_deg, lon_deg, h_m = _ecef_to_geodetic(*approx_xyz)
        R_enu = _enu_matrix(lat_deg, lon_deg)

        phase_sats = sorted({s for ep in epochs for s in ep["obs"] if s in sp3_data})
        imap = {s: 5 + i for i, s in enumerate(phase_sats)}
        n_state = 5 + len(phase_sats)

        x = np.zeros((n_state, 1), dtype=np.float64)
        P = np.zeros((n_state, n_state), dtype=np.float64)
        P[0:3, 0:3] = np.eye(3) * 100.0
        P[3, 3] = 1e8
        P[4, 4] = 0.04
        Q = np.zeros((n_state, n_state), dtype=np.float64)
        Q[0:3, 0:3] = np.eye(3) * 1e-8
        Q[3, 3] = 1e8
        Q[4, 4] = 1e-8

        amb_init = set()
        clk_init = False
        phase_rms_list = []

        for ep in epochs:
            sod = ep["sod"]
            obs_items = []
            for prn, (p_if, l_if) in ep["obs"].items():
                if prn not in sp3_data:
                    continue
                tau = 0.075
                pos_r = None
                rho = None
                for _ in range(4):
                    p_pos, _ = interp_sp3_pos_clk(sp3_data[prn], sod - tau, order=10)
                    if p_pos is None:
                        pos_r = None
                        break
                    th = OMEGA_E * tau
                    R3 = np.array([
                        [np.cos(th), np.sin(th), 0.0],
                        [-np.sin(th), np.cos(th), 0.0],
                        [0.0, 0.0, 1.0],
                    ])
                    pos_r = R3 @ p_pos
                    rho = float(np.linalg.norm(pos_r - approx_xyz))
                    tau = rho / C
                if pos_r is None or rho is None:
                    continue
                t_tx = sod - tau
                _, sat_clk = interp_sp3_pos_clk(sp3_data[prn], t_tx, order=10)
                p0, _ = interp_sp3_pos_clk(sp3_data[prn], t_tx, order=10)
                pa, _ = interp_sp3_pos_clk(sp3_data[prn], t_tx + 0.5, order=10)
                pb, _ = interp_sp3_pos_clk(sp3_data[prn], t_tx - 0.5, order=10)
                if sat_clk is None or p0 is None or pa is None or pb is None:
                    continue
                sat_clk_rel = sat_clk - 2.0 * float(np.dot(p0, pa - pb)) / C
                _, el = _sat_az_el(approx_xyz, pos_r, lat_deg, lon_deg)
                if el < elev_mask:
                    continue
                trop = _saastamoinen_m(lat_deg, h_m, el)
                e_vec = -(pos_r - approx_xyz) / rho
                geo = np.r_[e_vec, 1.0, _trop_mf(el)]
                y_code = p_if + sat_clk_rel - trop - rho
                y_phase = l_if + sat_clk_rel - trop - rho
                obs_items.append((prn, el, geo, y_code, y_phase))

            if len(obs_items) < 5:
                continue
            if not clk_init:
                x[3, 0] = float(np.median([it[3] for it in obs_items]))
                clk_init = True

            x_pred = x.copy()
            x_pred[4, 0] = np.clip(x_pred[4, 0], -0.5, 0.5)
            P_pred = P + Q

            new_set = set()
            for prn, _, geo, _, y_phase in obs_items:
                j = imap[prn]
                if prn not in amb_init:
                    x_pred[j, 0] = y_phase - float(geo @ x_pred[:5, 0])
                    P_pred[j, :] = 0.0
                    P_pred[:, j] = 0.0
                    P_pred[j, j] = 100.0
                    amb_init.add(prn)
                    new_set.add(prn)

            rows, y_vec, sigs, kinds, owners = [], [], [], [], []
            for prn, el, geo, y_code, y_phase in obs_items:
                hc = np.zeros(n_state)
                hc[:5] = geo
                rows.append(hc)
                y_vec.append(y_code)
                sigs.append(1.5)
                kinds.append(0)
                owners.append(prn)

                hp = hc.copy()
                hp[imap[prn]] = 1.0
                rows.append(hp)
                y_vec.append(y_phase)
                sigs.append(0.02)
                kinds.append(1)
                owners.append(prn)

            H = np.asarray(rows, dtype=np.float64)
            y_arr = np.asarray(y_vec, dtype=np.float64).reshape(-1, 1)
            kinds_arr = np.asarray(kinds)
            innov = y_arr - H @ x_pred
            iv = innov.ravel()

            mults = np.ones(len(iv), dtype=np.float64)
            for kd, floor in ((0, 0.5), (1, 0.02)):
                sel = kinds_arr == kd
                if np.sum(sel) >= 5:
                    v = iv[sel]
                    med = np.median(v)
                    sig = max(1.4826 * np.median(np.abs(v - med)), floor)
                    z = np.abs(v - med) / sig
                    bad = z > 3.5
                    m_sub = np.ones(len(v), dtype=np.float64)
                    m_sub[bad] = np.clip((z[bad] / 3.5) ** 2, 1.0, 1e6)
                    mults[sel] = m_sub

            el_arr = np.asarray([it[1] for it in obs_items for _ in (0, 1)], dtype=np.float64)
            sin_el = np.maximum(np.sin(np.radians(el_arr)), 0.2588)
            R_mat = np.diag(((np.asarray(sigs) / sin_el) ** 2) * mults)
            S_mat = H @ P_pred @ H.T + R_mat
            K_mat = np.linalg.solve(S_mat, (P_pred @ H.T).T).T
            x = x_pred + K_mat @ innov
            x[4, 0] = np.clip(x[4, 0], -0.5, 0.5)
            IKH = np.eye(n_state) - K_mat @ H
            P = IKH @ P_pred @ IKH.T + K_mat @ R_mat @ K_mat.T

            post = (y_arr - H @ x).ravel()
            p_sel = (kinds_arr == 1) & (mults <= 1.0001) & np.array([o not in new_set for o in owners])
            if np.any(p_sel):
                phase_rms_list.append(float(np.sqrt(np.mean(post[p_sel] ** 2))))

        est_xyz = approx_xyz + x[:3, 0]
        est_lat, est_lon, est_h = _ecef_to_geodetic(*est_xyz)
        phase_rms_mean = float(np.mean(phase_rms_list)) if phase_rms_list else 0.0

        ref_xyz = None
        for key in ("REF_X", "REF_Y", "REF_Z"):
            val = parameters.get(key)
            if val is not None:
                try:
                    fval = float(val)
                    if np.isfinite(fval) and abs(fval) > 1.0:
                        if ref_xyz is None:
                            ref_xyz = [None, None, None]
                        idx_map = {"REF_X": 0, "REF_Y": 1, "REF_Z": 2}
                        ref_xyz[idx_map[key]] = fval
                except (TypeError, ValueError):
                    pass
        if ref_xyz is not None and all(v is not None for v in ref_xyz):
            ref_arr = np.asarray(ref_xyz, dtype=np.float64)
        else:
            ref_arr = lookup_ref_xyz_from_file(ref_file, marker)

        de_cm = dn_cm = du_cm = h2d_cm = n3d_cm = 0.0
        if ref_arr is not None:
            d_xyz = est_xyz - ref_arr
            de, dn, du = R_enu @ d_xyz
            de_cm, dn_cm, du_cm = float(de * 100.0), float(dn * 100.0), float(du * 100.0)
            h2d_cm = float(np.hypot(de_cm, dn_cm))
            n3d_cm = float(np.linalg.norm(d_xyz) * 100.0)
            feedback.pushInfo(
                f"{marker} SP3 IF PPP | Phase RMS={phase_rms_mean:.4f} m | "
                f"dENU (cm)=({de_cm:+.2f}, {dn_cm:+.2f}, {du_cm:+.2f}) | 2D={h2d_cm:.2f} cm | 3D={n3d_cm:.2f} cm"
            )
        else:
            feedback.pushInfo(f"{marker} SP3 IF PPP | Phase RMS={phase_rms_mean:.4f} m | XYZ={np.round(est_xyz, 4)}")

        fields = QgsFields()
        fields.append(QgsField("marker", QVariant.String))
        fields.append(QgsField("epochs", QVariant.Int))
        fields.append(QgsField("phase_rms_m", QVariant.Double))
        fields.append(QgsField("ecef_x", QVariant.Double))
        fields.append(QgsField("ecef_y", QVariant.Double))
        fields.append(QgsField("ecef_z", QVariant.Double))
        fields.append(QgsField("de_cm", QVariant.Double))
        fields.append(QgsField("dn_cm", QVariant.Double))
        fields.append(QgsField("du_cm", QVariant.Double))
        fields.append(QgsField("h2d_cm", QVariant.Double))
        fields.append(QgsField("err3d_cm", QVariant.Double))

        sink, dest_id = self.parameterAsSink(parameters, self.OUTPUT_LAYER, context, fields, QgsWkbTypes.Point, QgsCoordinateReferenceSystem("EPSG:4326"))
        feat = QgsFeature(fields)
        feat.setGeometry(QgsGeometry.fromPointXY(QgsPointXY(est_lon, est_lat)))
        feat.setAttributes([
            marker,
            int(len(epochs)),
            phase_rms_mean,
            float(est_xyz[0]),
            float(est_xyz[1]),
            float(est_xyz[2]),
            de_cm,
            dn_cm,
            du_cm,
            h2d_cm,
            n3d_cm,
        ])
        sink.addFeature(feat)
        return {self.OUTPUT_LAYER: dest_id}

    def name(self):
        return "sp3_if_ppp"

    def displayName(self):
        return "SP3 + IF PPP Static Filter"

    def group(self):
        return "GNSS Filtering"

    def groupId(self):
        return "gnss_filtering"

    def createInstance(self):
        return Sp3IfPppAlgorithm()

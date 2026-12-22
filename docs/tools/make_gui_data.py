#!/usr/bin/env python3
"""Build the data files of the browser page (docs/data) from the Zenodo dataset.

    python make_gui_data.py --zenodo ZENODO_CSV_DIR --jup365 path/to/jup365.bsp \
                            --tf-dir ../../matlab --out ../data [--sat io europa ...]

For each satellite it
  1. reads Tables D.1-D.4 (<sat>_libration_terms.csv) and the integrated Euler
     angles (<sat>_euler_icrf.csv, sampled every 6 hours);
  2. computes rho, iota*sigma and tau from the Euler angles with the mean
     elements of the paper and the rotation R^P_I of <SAT>_LP.tf;
  3. refines the period and phase of every term whose rounded period would drift
     by more than 0.01 rad over the span, keeping each value within the last
     printed digit of the table, and fits a quadratic polynomial;
  4. measures the RMS difference of the pole direction and of W from the
     integrated Euler angles, and stores the radius of Table 1 of the paper;
  5. samples the orbit normal (relative to Jupiter) from JUP365 once a day and
     writes it in the Laplace frame as float32 (x, y) pairs.

Requires numpy and spiceypy.
"""
import argparse
import csv
import json
import os
import re

import numpy as np
import spiceypy as sp

SATS = ['io', 'europa', 'ganymede', 'callisto']
NAIF = {'io': 501, 'europa': 502, 'ganymede': 503, 'callisto': 504}
PARAMS = ['rho', 'iotasigma', 'tau']
# Mean elements and mean inclination (table "Mean elements" of the paper):
# Omega0 (deg), Omegadot (deg/day), u0 (deg), udot (deg/day), iota (deg)
MEAN = {'io':       (260.516327, -0.1328044705, 119.422288, 203.6217627661, 0.03885),
        'europa':   (184.059434, -0.0326353804, 30.416344, 101.4073597306, 0.52008),
        'ganymede': (58.974148, -0.0071736337, 162.670010, 50.3247810105, 0.22122),
        'callisto': (309.351743, -0.0017361439, 131.009457, 21.5728084081, 0.39226)}
# Radii (km) of Table 1 of the paper, for displacements on the surface
RADIUS = {'io': 1821.6, 'europa': 1565.0, 'ganymede': 2631.2, 'callisto': 2410.3}
WINDOWS = {'1yr': 365.25, '10yr': 3652.5, '100yr': 36525.0, 'all': 1e9}


# ------------------------------------------------------------------ rotations
def Rz(a):
    c, s = np.cos(a), np.sin(a)
    z, o = np.zeros_like(a), np.ones_like(a)
    return np.stack([np.stack([c, s, z], -1), np.stack([-s, c, z], -1), np.stack([z, z, o], -1)], -2)


def Rx(a):
    c, s = np.cos(a), np.sin(a)
    z, o = np.zeros_like(a), np.ones_like(a)
    return np.stack([np.stack([o, z, z], -1), np.stack([z, c, s], -1), np.stack([z, -s, c], -1)], -2)


def R313(phi, theta, psi):
    """R(phi, theta, psi) = Rz(psi) Rx(theta) Rz(phi): ICRF (or P) -> body."""
    return Rz(psi) @ Rx(theta) @ Rz(phi)


def euler313(R):
    return (np.arctan2(R[:, 2, 0], -R[:, 2, 1]), np.arccos(np.clip(R[:, 2, 2], -1, 1)),
            np.arctan2(R[:, 0, 2], R[:, 1, 2]))


def wrap(a):
    return (a + np.pi) % (2 * np.pi) - np.pi


# ---------------------------------------------------------------------- input
def read_tf(tf_dir, sat):
    """R^P_I: columns are the Laplace-frame axes in the ICRF (TKFRAME matrix, column-major)."""
    s = open(os.path.join(tf_dir, f'{sat.upper()}_LP.tf')).read()
    v = [float(x) for x in re.search(r'MATRIX\s*=\s*\(([^)]*)\)', s).group(1).split()]
    return np.array(v).reshape(3, 3).T


def read_terms(zdir, sat):
    return list(csv.DictReader(open(os.path.join(zdir, f'{sat}_libration_terms.csv'))))


def read_euler(zdir, sat, step):
    t, E = [], []
    with open(os.path.join(zdir, f'{sat}_euler_icrf.csv')) as f:
        next(f)
        for k, line in enumerate(f):
            if k % step:
                continue
            v = line.split(',')
            t.append(float(v[0]))
            E.append([float(v[1]), float(v[2]), float(v[3])])
    return np.array(t) / 86400.0, np.array(E)


def half_ulp(text):
    text = text.strip()
    return 0.5 * 10.0 ** (-(len(text) - text.index('.') - 1)) if '.' in text else 0.5


# ------------------------------------------------------------------- analysis
def libration_from_euler(td, E, RPI, sat):
    O0, Od, u0, ud, iota_deg = MEAN[sat]
    Ob, ub, iota = np.radians(O0 + Od * td), np.radians(u0 + ud * td), np.radians(iota_deg)
    fp, thp, psp = euler313(R313(E[:, 0], E[:, 1], E[:, 2]) @ RPI)
    return {'rho': thp - iota, 'iotasigma': iota * wrap(fp - Ob), 'tau': wrap(fp + psp - np.pi - ub - Ob)}


def refine(td, y, rows, p, windows=(730, 7305, 36525, 1e9), n_it=3, chunk=150000, sig=20e-6):
    s = np.array([float(r[f'{p}_s_urad']) for r in rows]) * 1e-6
    T0 = np.array([float(r[f'{p}_T_days']) for r in rows])
    ph0 = np.array([float(r[f'{p}_phi_rad']) for r in rows])
    sT = np.array([half_ulp(r[f'{p}_T_days']) for r in rows])
    sP = np.array([half_ulp(r[f'{p}_phi_rad']) for r in rows])
    w0, sW = 2 * np.pi / T0, 2 * np.pi * sT / T0 ** 2
    act = np.where(sW * np.max(np.abs(td)) > 0.01)[0]
    n, tc = len(act), td / 36525.0
    w, ph, a = w0.copy(), ph0.copy(), np.zeros(3)
    for W in windows:
        sel = np.abs(td) <= W
        tw, yw, cw = td[sel], y[sel], tc[sel]
        tscale = np.max(np.abs(tw))
        for _ in range(n_it):
            N, b = np.zeros((3 + 2 * n, 3 + 2 * n)), np.zeros(3 + 2 * n)
            for k in range(0, len(tw), chunk):
                t, c = tw[k:k + chunk], cw[k:k + chunk]
                arg = np.outer(t, w) + ph
                r = yw[k:k + chunk] - (a[0] + a[1] * c + a[2] * c ** 2 + np.sin(arg) @ s)
                cs = np.cos(arg[:, act]) * s[act]
                J = np.empty((len(t), 3 + 2 * n))
                J[:, 0], J[:, 1], J[:, 2] = 1, c, c ** 2
                J[:, 3:3 + n] = cs * (t[:, None] / tscale)
                J[:, 3 + n:] = cs
                N += J.T @ J / sig ** 2
                b += J.T @ r / sig ** 2
            pw, pp = 1 / (sW[act] * tscale) ** 2, 1 / sP[act] ** 2
            N[3:3 + n, 3:3 + n] += np.diag(pw)
            b[3:3 + n] -= pw * (w[act] - w0[act]) * tscale
            N[3 + n:, 3 + n:] += np.diag(pp)
            b[3 + n:] -= pp * (ph[act] - ph0[act])
            dx = np.linalg.solve(N, b)
            a += dx[:3]
            w[act] = np.clip(w[act] + dx[3:3 + n] / tscale, w0[act] - sW[act], w0[act] + sW[act])
            ph[act] = np.clip(ph[act] + dx[3 + n:], ph0[act] - sP[act], ph0[act] + sP[act])
    return 2 * np.pi / w, ph, a


def model(td, s_urad, T, ph, a):
    s, w, c = np.asarray(s_urad) * 1e-6, 2 * np.pi / np.asarray(T), td / 36525.0
    m = np.empty_like(td)
    for k in range(0, len(td), 200000):
        m[k:k + 200000] = np.sin(np.outer(td[k:k + 200000], w) + ph) @ s
    return m + a[0] + a[1] * c + a[2] * c ** 2


def rms_windows(td, r):
    return {k: round(float(np.sqrt(np.mean(r[np.abs(td) <= W] ** 2)) * 1e6), 1) for k, W in WINDOWS.items()}


def orbit_normals(sat, td, RPI):
    n = np.empty((len(td), 3))
    for k, t in enumerate(td):
        st = sp.spkgeo(NAIF[sat], t * 86400.0, 'J2000', 599)[0]
        h = np.cross(st[:3], st[3:])
        n[k] = h / np.linalg.norm(h)
    return n @ RPI      # rows: n in the Laplace frame


# ----------------------------------------------------------------------- main
def build(sat, args):
    rows, RPI = read_terms(args.zenodo, sat), read_tf(args.tf_dir, sat)
    td, E = read_euler(args.zenodo, sat, args.step)
    lib = libration_from_euler(td, E, RPI, sat)
    O0, Od, u0, ud, iota_deg = MEAN[sat]
    S = {'mean': {'Omega0_deg': O0, 'Omegadot_deg_day': Od, 'u0_deg': u0, 'udot_deg_day': ud, 'iota_deg': iota_deg},
         'R_PI': RPI.tolist(), 'radius_km': RADIUS[sat], 'params': {}, 'span_days': [float(td.min()), float(td.max())]}
    fit = {}
    for p in PARAMS:
        T, ph, a = refine(td, lib[p], rows, p)
        s_urad = [float(r[f'{p}_s_urad']) for r in rows]
        fit[p] = model(td, s_urad, T, ph, a)
        S['params'][p] = {
            'terms': [{'j': int(r['j']), 's': s_urad[k], 'T': r[f'{p}_T_days'], 'ph': r[f'{p}_phi_rad'],
                       'id': r[f'{p}_identification'], 'Tr': float(T[k]), 'phr': float(ph[k])} for k, r in enumerate(rows)],
            'poly_urad': [float(c * 1e6) for c in a],
            'rms_urad': rms_windows(td, lib[p] - fit[p])}
    # pole direction and W from the series, against the integrated Euler angles
    iota = np.radians(iota_deg)
    sig = fit['iotasigma'] / iota
    Ob, ub = np.radians(O0 + Od * td), np.radians(u0 + ud * td)
    RIB_s = R313(Ob + sig, iota + fit['rho'], ub + np.pi - sig + fit['tau']) @ RPI.T
    RIB = R313(E[:, 0], E[:, 1], E[:, 2])
    dpole = np.arccos(np.clip((RIB[:, 2, :] * RIB_s[:, 2, :]).sum(1), -1, 1))
    dW = wrap(euler313(RIB_s)[2] - E[:, 2])
    S['accuracy_urad'] = {'pole': rms_windows(td, dpole), 'W': rms_windows(td, dW)}
    # orbit normal, once a day
    tn = np.arange(S['span_days'][0], S['span_days'][1] + 0.5, 1.0)
    n = orbit_normals(sat, tn, RPI)
    n[:, :2].astype('<f4').tofile(os.path.join(args.out, f'orbit_{sat}.bin'))
    S['orbit'] = {'file': f'data/orbit_{sat}.bin', 't0_days': float(tn[0]), 'dt_days': 1.0, 'n': int(len(tn))}
    return S


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--zenodo', required=True, help='folder with the Zenodo CSV files')
    ap.add_argument('--jup365', required=True, help='path of jup365.bsp')
    ap.add_argument('--tf-dir', default=os.path.join(os.path.dirname(__file__), '..', '..', 'matlab'))
    ap.add_argument('--out', default=os.path.join(os.path.dirname(__file__), '..', 'data'))
    ap.add_argument('--sat', nargs='+', default=SATS, choices=SATS)
    ap.add_argument('--step', type=int, default=6, help='use one Euler-angle row every STEP hours (default 6)')
    args = ap.parse_args()
    sp.furnsh(args.jup365)
    os.makedirs(args.out, exist_ok=True)
    path = os.path.join(args.out, 'librations.json')
    out = json.load(open(path)) if os.path.exists(path) else {}
    out['meta'] = {'paper': 'Macri, G. & Casotto, S. (2026), Cassini states and librations of the Galilean satellites: '
                            'A numerical approach in Euler angles, A&A',
                   'zenodo': 'https://doi.org/10.5281/zenodo.21440076'}
    out.setdefault('satellites', {})
    for sat in args.sat:
        out['satellites'][sat] = build(sat, args)
        print(sat, out['satellites'][sat]['accuracy_urad'], flush=True)
    json.dump(out, open(path, 'w'), separators=(',', ':'))


if __name__ == '__main__':
    main()

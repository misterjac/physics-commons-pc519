"""Reanalyse Stengel et al. Fig. 1 EPS and published fixed-D tables."""
import argparse
import bisect
import hashlib
import itertools
import re
import tarfile


def local_fields(archive):
    with tarfile.open(archive, "r:*") as handle:
        raw = handle.extractfile("fig1.eps").read()
    assert hashlib.sha256(raw).hexdigest() == (
        "287cef3dd5dc0287ed08521ddd49680f50396330f663c69e2b0c2455aac20d4d"
    )
    paths = re.findall(
        r"Color2 SC\n\[\] 0 SD\n0\.0045 SLW\nn\n((?:[\d.]+ [\d.]+ [ml]\n){150,})",
        raw.decode("latin1"),
    )
    left, = [p for p in paths if p.startswith("0.1499 ")]
    points = [(float(x), (float(y) - 0.5960) / 16.20)
              for x, y in re.findall(r"([\d.]+) ([\d.]+) [ml]", left)]
    print("PTO/SrRuO3, Fig. 1, left. Polyline vertices:", len(points))
    xs, ys = zip(*points)
    assert all(x < y for x, y in zip(xs, xs[1:]))

    def ordinate(x):
        j = bisect.bisect_right(xs, x) - 1
        return ys[j] + (x-xs[j]) * (ys[j+1]-ys[j]) / (xs[j+1]-xs[j])

    def segment(a, b):
        p = [(a, ordinate(a)), *((x, y) for x, y in points if a < x < b),
             (b, ordinate(b))]
        area = sum((x1-x0)*(y0+y1)/2 for (x0, y0), (x1, y1) in zip(p, p[1:]))
        values = [y for _, y in p]
        return area / (b-a), min(values), max(values)

    for name, a, b in [("Ti1--Ti2", .4356, .5245), ("AO--Ti2", .4810, .5245),
                       ("Ti2 + one indicated spacing", .5245, .6134)]:
        mean, lo, hi = segment(a, b)
        edge_test = max(abs(segment(a+da, b+db)[0]-mean)
                        for da, db in itertools.product((-.0001, .0001), repeat=2))
        mv_per_nm = mean * .00455 / 8.8541878128e-12 * 1e-6
        print(f"{name}: mean {mean:.8f}, range [{lo:.8f},{hi:.8f}], "
              f"field step {mv_per_nm:.4f} mV/nm, endpoint test {edge_test:.8f}")
        assert mean < -.002 and (a == .4356 or hi < 0)

    bulk = .439 - 2*1.727
    print(f"Table 1: stack +{.439*.00455*1000:.5f} mV; bulk assigned {bulk*.00455*1000:.5f} mV; "
          f"interfaces +{2*1.727*.00455*1000:.5f} mV; critical cells {-2*1.727/(bulk/6.5):.4f}")


def pt_bto():
    electron_volts = 27.211386246
    dsigma = .1 * 1.602176634e-19 / (7.276 * 5.29177210903e-11)**2

    def change(a2, a3):
        x1, x2 = .4-.364, .5-.364
        return electron_volts * (x2-x1) * (a2 + a3*(x1+x2)/2)

    bulk, interfaces = change(.0501, .0589), change(.0895, .2245)
    print(f"Pt/BTO/Pt, 5 cells, 0.4-->0.5 e: delta sigma {dsigma:.6f} C/m^2; "
          f"bulk cell {bulk:+.6f} V, interface pair {interfaces:+.6f} V, "
          f"stack {5*bulk+interfaces:+.6f} V")
    assert interfaces > bulk > 0


def tricolor():
    # Wu et al. Supplement Tables I, II. Only odd terms contribute at D=0.
    ao_eci = [2.2771, .1113, .0819, .0034, .0007, -.0018, .0197, .0031, .0026, .0013]
    ti_eci = [1.5292, -.0097, -.0060, .0075, -.0013, -.0076, .0033, -.0018]
    seq = [0, 1, -1]  # Sr, Ba, Ca
    ao, ti = [], []
    for j in range(3):
        a,b,c,d,e = [seq[(j+i)%3] for i in range(-2,3)]
        ao_features = [1, c, c*c, b+d, b*b+d*d, a+e, c*(b+d), c*(a+e), b*d, a*b+d*e]
        # Ti is between c and d. b and e are the next-nearest AO planes.
        ti_features = [1, c+d, b*b+e*e, b+e, c*c+d*d, b*c+d*e, c*d, b*d+c*e]
        ao.append(sum(k*s for k,s in zip(ao_eci, ao_features)))
        ti.append(sum(k*s for k,s in zip(ti_eci, ti_features)))
    total = sum(ao+ti)
    shares = [(a+(ti[j-1]+ti[j])/2)/total for j,a in enumerate(ao)]
    assert abs(sum(shares)-1) < 1e-12
    print("Wu 1S1B1C, fractions of total dipole slope at D=0 "
          "(AO plus half of each neighboring TiO2):",
          ", ".join(f"{name} {share:.8f}" for name, share in zip("SBC", shares)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", help="source tarball from https://arxiv.org/src/0811.0632")
    local_fields(parser.parse_args().archive)
    pt_bto()
    tricolor()

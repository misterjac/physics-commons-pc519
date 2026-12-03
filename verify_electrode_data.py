"""Read four measured/fitted PTO/SRO capacitance traces from the published Figure 10."""
import argparse
import hashlib
from pathlib import Path
from statistics import median

import numpy as np
import pypdfium2 as pdfium

PAPER = "e81d28ea4760a55871410578ad71f10690d0ab200f0c1eed56122579bf639216"
THICKNESS = np.array([8.,11.,17.,26.])
COLORS = [(59,93,170),(104,117,130),(227,159,63),(208,47,52)]


def read_trace(img, t, color, xshift=0):
    # At 3 pixels/PDF point the 0 K and 300 K ticks are x=235,861 and the
    # 0.10 / 0.40 F/m² ticks are y=709,328. Avoid legend below the curves.
    x=round(235+t*(861-235)/300)+xshift
    lower=550 if x>580 else 762
    pixels=img[222:lower, x-1:x+2, :3].astype(int)
    mask=np.max(abs(pixels-np.array(color)),axis=2) <= 6
    rows=np.where(mask)[0]+222
    if not len(rows):
        raise ValueError(f"No data for temperature {t} and color {color}")
    return .1+(709-median(rows))/1270


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paper",type=Path)
    opt=parser.parse_args()
    assert hashlib.sha256(opt.paper.read_bytes()).hexdigest()==PAPER
    doc=pdfium.PdfDocument(opt.paper)
    img=np.asarray(doc[7].render(scale=3).to_pil().convert("RGB"))
    print("Hadjimichael et al., Figure 10. C/A in F/m². Column order: 8, 11, 17, 26 PTO unit cells.")
    print("T/K      fitted capacitances from curves           common intercept and thickness slope"
          " of A/C (m²/F, per cell), RMS residual")
    for t in (30,60,100,150,200,250,295):
        cap=np.array([read_trace(img,t,c) for c in COLORS])
        assert np.all(np.diff(cap)<0)
        inv=1/cap
        coef=np.polynomial.polynomial.polyfit(THICKNESS,inv,1)
        rms=np.sqrt(np.mean((inv-coef[0]-THICKNESS*coef[1])**2))
        shift=max(abs(cap[i]-read_trace(img,t,c,d)) for i,c in enumerate(COLORS) for d in (-2,2))
        assert shift < .005
        print(f"{t:3}   "+" ".join(f"{z:.4f}" for z in cap)+f"       {coef[0]:.4f}  {coef[1]:.5f}   {rms:.4f}")
        if t==295:
            print("  Interface crossover for a single symmetric contact, 2C/A:"
                  +" ".join(f"{v:.4f}" for v in 2*cap)+" F/m²")
            for ci in (.6,1.):
                print(f"  Per-layer inverse slope using contact {ci:.1f} F/m²:"
                      +" ".join(f"{x:.4f}" for x in inv-2/ci)+" m²/F")
            print(f"  Interface-independent difference A/C(26)-A/C(8)={inv[-1]-inv[0]:.4f} m²/F"
                  " if the two-contact term transfers.")
    print("Original figure contains equivalent-circuit fits to experimental impedance."
          " Temperatures are compared at fixed small-signal bias protocol.")


if __name__=="__main__":
    main()

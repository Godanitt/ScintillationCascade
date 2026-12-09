"""Build reactions.csv = Ar base (models/Ar/stankov2022, unchanged rows) + Ar**/CF4 quenching + CF3.

Run: python models/ArCF4/v1/build_reactions.py   (writes reactions.csv next to this script)

To make a new version, copy this folder to models/ArCF4/v2/, edit the constants below (or the
rows directly) and re-run it there; model.toml decides how inputs map to states and channels.

Model (same linear-cascade / rate-matrix form as the Ar base):
  Ar** = 2p10..2p1 and the lumped hl. In the Ar base, hl decays collisionally to 2p1 (row 289,
  hl + Ar -> 2p1 + Ar, k = 1e-17 m3/s, estimated). The resolved 3d5/2s4/3d2/2s2/3s1' (rows 410-434)
  carry only their Ballou Table V radiative channels: no quenching rows are added for them.
  Ar** + M quenching, k (m3/s): CF4 1.80e-16, N2 1.58e-16, CH4 6.53e-16, CO2 6.33e-16.
  Ar**(DIRECT) + CF4 -> CF3*(2A2'')         (resonant transfer; all 2p10..2p1)
  other Ar**  + CF4 -> CF3**                 (same pool as electron-impact CF4 NEUTRAL DISS >= 12.9 eV,
                                              which enters as an initial population of CF3_hi)
  CF3** -> CF3*(2A2'') 9 %, non-emitting 91 %
  CF3*(2A2'') radiative 100 %: -> 1A2'' 630 nm (85 %), -> 1A1' 260 nm (15 %)
A values of CF3 channels are placeholders: only branching ratios matter for yields.
Rows depending on a non-Ar density have no 1 bar/300 K/1 mm reference rate (it depends on the mixture).
"""

from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
AR_BASE = HERE.parents[1] / "Ar" / "stankov2022" / "reactions.csv"
TWO_P = ["2p10", "2p9", "2p8", "2p7", "2p6", "2p5", "2p4", "2p3", "2p2", "2p1"]
AR_STARSTAR = [*TWO_P, "hl"]
DIRECT = TWO_P  # Ar** states that transfer resonantly to CF3*(2A2''); the rest feed CF3**
K_QUENCH = {"CF4": 1.80e-16, "N2": 1.58e-16, "CH4": 6.53e-16, "CO2": 6.33e-16}
CF3_HI_TO_2A2 = 0.09
BR_VIS, BR_UV = 0.85, 0.15
PLACEHOLDER_A = 1e9


def cf4_block(first_id):
    rows, i = [], first_id
    for gas, k in K_QUENCH.items():
        for state in AR_STARSTAR:
            if gas == "CF4":
                product = "CF3_2A2pp" if state in DIRECT else "CF3_hi"
                final = f"ground + {product} + F_atom"
                target = "resonant to CF3*(2A2'')" if state in DIRECT else "to CF3** pool"
                ref = f"k_Q(Ar**,CF4); {target} [direct: {'/'.join(DIRECT)}]"
            else:
                final, ref = f"ground + {gas}_quenched", f"k_Q(Ar**,{gas}); products not modelled"
            rows.append(dict(id=i, initial=state, final=final, process=f"{gas}_quenching", coefficient=k,
                             unit="m3/s", rate_law=f"k*n_{gas}", photon=0, reference=ref))
            i += 1
    rows += [
        dict(id=i, initial="CF3_hi", final="CF3_2A2pp", process="CF3_relaxation",
             coefficient=CF3_HI_TO_2A2 * PLACEHOLDER_A, unit="s^-1", rate_law="A", photon=0,
             reference=f"{CF3_HI_TO_2A2:.0%} of CF3** -> CF3*(2A2''); A placeholder"),
        dict(id=i + 1, initial="CF3_hi", final="CF3_dark", process="CF3_relaxation",
             coefficient=(1 - CF3_HI_TO_2A2) * PLACEHOLDER_A, unit="s^-1", rate_law="A", photon=0,
             reference="rest of CF3** non-emitting; A placeholder"),
        dict(id=i + 2, initial="CF3_2A2pp", final="CF3_1A2pp", process="radiative",
             coefficient=BR_VIS * PLACEHOLDER_A, unit="s^-1", rate_law="A", photon=1,
             reference=f"2A2''->1A2'' BR {BR_VIS:.0%}, radiative 100 %; A placeholder",
             wavelength_nm=630.0, band="CF3_630nm"),
        dict(id=i + 3, initial="CF3_2A2pp", final="CF3_1A1p", process="radiative",
             coefficient=BR_UV * PLACEHOLDER_A, unit="s^-1", rate_law="A", photon=1,
             reference=f"2A2''->1A1' BR {BR_UV:.0%}, radiative 100 %; A placeholder",
             wavelength_nm=260.0, band="CF3_260nm"),
    ]
    return pd.DataFrame(rows)


def build():
    ar = pd.read_csv(AR_BASE)
    first_id = (int(ar.id.max()) // 100 + 1) * 100 + 500  # 1000 for the current Ar base
    table = pd.concat([ar, cf4_block(first_id)], ignore_index=True)
    return table[[*ar.columns, "wavelength_nm", "band"]]


if __name__ == "__main__":
    table = build()
    table.to_csv(HERE / "reactions.csv", index=False)
    print(f"wrote reactions.csv: {len(table)} rows")

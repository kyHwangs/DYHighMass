#!/usr/bin/env python3
"""
POWHEG LHE -> ROOT (flat TTree "Events")

XML 파서를 쓰지 않고 <event> 블록만 줄 단위로 읽는다.
(POWHEG LHE header에는 powheg.input / svn 정보가 그대로 들어가서 XML로는 깨진 경우가 많음)
필요 패키지: numpy, uproot   (pylhe 불필요)

사용법:
    python3 lhe2root.py pwgevents.lhe                       # -> pwgevents.root
    python3 lhe2root.py run_weak_200_500/pwgevents-*.lhe -o weak_200_500.root

저장 branch (이벤트당 1개 값):
    weight      : XWGTUP (pb)
    nevt_file   : 그 이벤트가 들어 있던 LHE 파일의 총 이벤트 수
    file_index  : 입력 파일 번호 (0, 1, ...)
    scale       : SCALUP
    mll, ptll, yll         : 렙톤 쌍의 질량, pT, rapidity
    lep1_pt/eta/phi        : 렙톤 (pdg = +lepton, 예: mu-)
    lep2_pt/eta/phi        : 반렙톤 (pdg = -lepton, 예: mu+)
    n_extra     : 렙톤 외 final-state parton/photon 수 (POWHEG: 보통 0 또는 1)
    extra_pt    : 그 중 가장 큰 pT (없으면 0)

정규화:  dsigma(bin) [pb] = sum(weight in bin) / nevt_file   (파일별로)
"""
import argparse, gzip, math, os
import numpy as np
import uproot


def open_any(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def kin(px, py, pz):
    pt = math.hypot(px, py)
    if pt > 0:
        eta = math.asinh(pz / pt)
    else:
        eta = math.copysign(999.0, pz)
    return pt, eta, math.atan2(py, px)


def convert_one(path, lep):
    cols = {k: [] for k in ("weight", "scale", "mll", "ptll", "yll",
                            "lep1_pt", "lep1_eta", "lep1_phi",
                            "lep2_pt", "lep2_eta", "lep2_phi",
                            "n_extra", "extra_pt")}
    n_total = 0
    n_bad = 0
    in_event = False
    lines = []

    with open_any(path) as f:
        for line in f:
            s = line.strip()
            if not in_event:
                if s.startswith("<event"):
                    in_event = True
                    lines = []
                continue
            if s.startswith("</event"):
                in_event = False
                n_total += 1
                # 첫 줄 = 이벤트 정보, 그 다음 NUP 줄 = 입자
                head = lines[0].split()
                nup = int(head[0])
                w, scale = float(head[2]), float(head[3])
                parts = [l.split() for l in lines[1:1 + nup]]

                lm = lp = None
                extra_pt = 0.0
                n_extra = 0
                for p in parts:
                    pid, st = int(p[0]), int(p[1])
                    if st != 1:
                        continue
                    mom = (float(p[6]), float(p[7]), float(p[8]), float(p[9]))
                    if pid == lep and lm is None:
                        lm = mom
                    elif pid == -lep and lp is None:
                        lp = mom
                    else:
                        n_extra += 1
                        extra_pt = max(extra_pt, math.hypot(mom[0], mom[1]))
                if lm is None or lp is None:
                    n_bad += 1
                    continue

                px, py, pz, E = (lm[i] + lp[i] for i in range(4))
                mll = math.sqrt(max(E * E - px * px - py * py - pz * pz, 0.0))
                ptll = math.hypot(px, py)
                yll = 0.5 * math.log((E + pz) / (E - pz)) if E > abs(pz) else math.copysign(999.0, pz)
                l1, l2 = kin(*lm[:3]), kin(*lp[:3])

                for k, v in (("weight", w), ("scale", scale), ("mll", mll), ("ptll", ptll), ("yll", yll),
                             ("lep1_pt", l1[0]), ("lep1_eta", l1[1]), ("lep1_phi", l1[2]),
                             ("lep2_pt", l2[0]), ("lep2_eta", l2[1]), ("lep2_phi", l2[2]),
                             ("n_extra", n_extra), ("extra_pt", extra_pt)):
                    cols[k].append(v)
                continue
            # 이벤트 내부: 빈 줄, '#' 주석, <rwgt> 같은 태그는 건너뜀
            if not s or s.startswith("#") or s.startswith("<"):
                continue
            lines.append(s)

    if n_bad:
        print(f"  [warn] {n_bad} events without a lepton pair (pdg {lep}) -> dropped")
    out = {k: np.asarray(v, dtype=np.int32 if k == "n_extra" else np.float64) for k, v in cols.items()}
    out["nevt_file"] = np.full(len(out["weight"]), n_total, dtype=np.int64)
    return out, n_total, float(out["weight"].sum())


def main():
    ap = argparse.ArgumentParser(description="POWHEG LHE -> flat ROOT TTree")
    ap.add_argument("inputs", nargs="+", help="LHE file(s), .lhe or .lhe.gz")
    ap.add_argument("-o", "--output", help="output ROOT file (default: <first input>.root)")
    ap.add_argument("--lepton", type=int, default=13, help="lepton PDG id (11=e, 13=mu)")
    args = ap.parse_args()

    out = args.output or os.path.basename(args.inputs[0]).replace(".lhe.gz", "").replace(".lhe", "") + ".root"
    chunks = []
    for i, fpath in enumerate(args.inputs):
        print(f"reading {fpath}")
        d, n, sw = convert_one(fpath, args.lepton)
        d["file_index"] = np.full(len(d["weight"]), i, dtype=np.int32)
        print(f"  events = {n}, sigma = sum(w)/N = {sw / n:.4f} pb")
        chunks.append(d)

    merged = {k: np.concatenate([c[k] for c in chunks]) for k in chunks[0]}
    with uproot.recreate(out) as fout:
        tree = fout.mktree("Events", {k: v.dtype for k, v in merged.items()})
        tree.extend(merged)
    print(f"wrote {out}  ({len(merged['weight'])} entries, tree 'Events')")


if __name__ == "__main__":
    main()
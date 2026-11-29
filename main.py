"""Vibration trend classification and onset estimation (make.fun bounty).

Reads one JSON line {"timestamps": [...], "values": [...]} from
$MAKEFUN_INPUT_DIR/<id>.in and writes {"label": ..., "onset_time": ...}
to $MAKEFUN_OUTPUT_DIR/<id>.out. Stdlib only, deterministic.
Method (all in log10 amplitude, robust medians throughout):
  1. Drop the low inactive-floor cluster when a large log-gap separates a
     tight low cluster from the active readings (guarded so a genuine
     large step is not mistaken for a floor).
  2. Flag isolated single-point glitches against neighbouring medians
     (kept as timestamps for rules A/B/C, dropped for level estimates).
  3. Rules A (<15 active) and B (active span <14 d) -> insufficient_data.
  4. Scan change-point splits (pre >=6 readings spanning >=10 d,
     post >=7 spanning >=14 d); pick the earliest split whose level
     shift is near-maximally significant. Post-segment shape decides
     the label: flat high -> step_stable, still rising -> sustained_rise,
     back near baseline -> spike_recovery.
  5. Rule C: a clear departure confined to the last 2-5 elevated
     readings, within 7 d of the tail midpoint -> insufficient_data.
  6. Otherwise no_change.
"""
import json
import math
import os
import sys

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")


def med(a):
    s = sorted(a)
    n = len(s)
    if n == 0:
        return 0.0
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def mad(a, c):
    return med([abs(x - c) for x in a]) if a else 0.0


def out(label, onset):
    return {"label": label, "onset_time": onset}


def classify(ts, vs):
    n = len(ts)
    y = [math.log10(v) for v in vs]
    # --- 1. inactive floor: large log-gaps below the overall median ---
    # Try gaps largest-first; accept the first whose low side is a tight
    # cluster far below the rest (the floor may itself have sub-levels,
    # so a slightly smaller gap with a tight low side beats a larger
    # gap spanning a loose low side).
    order = sorted(range(n), key=lambda i: y[i])
    sy = [y[i] for i in order]
    floor = [False] * n
    m_all = med(y)
    cands = []
    for k in range(2, n - 1):
        if sy[k] > m_all:
            break
        cands.append((sy[k + 1] - sy[k], k))
    cands.sort(reverse=True)
    for gap, k in cands:
        if gap < 0.3:
            break
        low = sy[:k + 1]
        hi = sy[k + 1:]
        ratio = 10 ** (med(low) - med(hi))
        spread = low[-1] - low[0]
        nlow = k + 1
        tmid = 0.5 * (ts[0] + ts[-1])
        low_after_mid = any(ts[i] > tmid for i in order[:k + 1])
        # Guard against mistaking a genuine large step's baseline for a
        # floor: a step baseline is a large share of readings confined
        # to before the midpoint; a floor is a small share, or recurs
        # after the midpoint.
        if ratio <= 0.2 and (spread <= 0.6 or (gap >= 1.0 and spread <= 0.9)) \
                and (nlow <= 0.35 * n or low_after_mid):
            for i in order[:k + 1]:
                floor[i] = True
            break
    at = [ts[i] for i in range(n) if not floor[i]]
    ay = [y[i] for i in range(n) if not floor[i]]
    na = len(at)
    # --- Rules A / B (active readings, glitches included as timestamps) ---
    if na < 15 or (na and at[-1] - at[0] < 14.0):
        return out("insufficient_data", None)
    # --- 2. isolated glitches: single point far from neighbours' median ---
    glitch = [False] * na
    for i in range(na):
        nb = [ay[j] for j in (i - 2, i - 1, i + 1, i + 2)
              if 0 <= j < na]
        if len(nb) >= 3 and abs(ay[i] - med(nb)) > 0.55:
            # neighbours must agree with each other (single excursion)
            if max(nb) - min(nb) < 0.5:
                glitch[i] = True
    ct = [at[i] for i in range(na) if not glitch[i]]
    cy = [ay[i] for i in range(na) if not glitch[i]]
    nc = len(ct)
    if nc < 15 or ct[-1] - ct[0] < 14.0:
        return out("insufficient_data", None)
    # --- 2b. recurring operating levels: if the clean values split into
    # two clusters and the lower cluster recurs across most of the span
    # (not a step baseline, which occupies only the early part), analyse
    # the upper level only. A/B counts above already used all active.
    sy2 = sorted(cy)
    best_gap2, best_k2 = 0.0, -1
    for k in range(len(sy2) - 1):
        g = sy2[k + 1] - sy2[k]
        if g > best_gap2:
            best_gap2, best_k2 = g, k
    if best_gap2 >= 0.3 and 0.15 * nc <= best_k2 + 1 <= 0.85 * nc:
        cut = 0.5 * (sy2[best_k2] + sy2[best_k2 + 1])
        low_ts = [ct[i] for i in range(nc) if cy[i] <= cut]
        if low_ts and low_ts[-1] - low_ts[0] >= 0.7 * (ct[-1] - ct[0]):
            keep = [i for i in range(nc) if cy[i] > cut]
            ct = [ct[i] for i in keep]
            cy = [cy[i] for i in keep]
            nc = len(ct)
    # --- helpers on the clean series ---
    scale = max(mad(cy, med(cy)), 0.02)
    third = max(1, nc // 3)
    # Baseline: earliest 10-reading window (first half) whose spread is
    # near-minimal -- a restart transient at the very start has a wide
    # spread, so it is skipped in favour of the settled baseline.
    def _win_mad(s):
        w = cy[s:s + 10]
        return mad(w, med(w)) if len(w) >= 6 else 9.9
    last_s = max(0, min(nc // 2, nc - 10))
    step_s = 1 if nc < 2000 else 5
    mads = [(_win_mad(s), s) for s in range(0, last_s + 1, step_s)]
    min_mad = min(m for m, _ in mads) if mads else 0.0
    bs = 0
    for m, s in mads:
        if m <= max(1.5 * min_mad, min_mad + 0.02):
            bs = s
            break
    bwin = cy[bs:bs + 10]
    base0 = med(bwin)
    mad0 = mad(bwin, base0)
    end_level = med(cy[-third:])
    mid_level = med(cy[third:2 * third])

    def seg_med(a, b):
        return med(cy[a:b])

    # --- 4a. spike scan (a spike can occupy a minority of the post
    # segment, so a post-median scan is blind to it): an elevated
    # 7-reading window, followed by a sustained return near baseline.
    W = 7
    wmeds = [med(cy[i:i + W]) for i in range(max(0, nc - W + 1))]
    spike = None
    for i in range(6, len(wmeds)):
        if ct[i - 1] - ct[0] < 10.0:
            continue
        if wmeds[i] - base0 < 0.15:
            continue
        j = i
        while j < len(wmeds) and wmeds[j] > base0 + 0.10:
            j += 1
        rec = None
        for k in range(j, len(wmeds)):
            if wmeds[k] - base0 < 0.12:
                rec = k
                break
        if rec is None:
            continue
        if nc - i < 7 or ct[-1] - ct[i] < 14.0:
            continue
        if med(cy[-7:]) - base0 >= 0.15:
            continue
        elev_end = min(nc, j + W - 1)
        if elev_end - i < 3 or ct[elev_end - 1] - ct[i] < 2.0:
            continue
        spike = ("spike_recovery", 0.5 * (ct[i - 1] + ct[i]))
        break
    if spike is not None:
        return out(*spike)

    # --- 4. does a change exist? change-point scan (existence only).
    # Binned medians keep this linear for 30000-point series.
    nb = 60
    bsz = max(1, nc // nb)
    bins = []
    for s in range(0, nc, bsz):
        bins.append((s, min(nc, s + bsz), med(cy[s:min(nc, s + bsz)])))
    bmed = [b[2] for b in bins]
    best = None  # (score, bin_index, shift)
    for bi in range(1, len(bins)):
        i = bins[bi][0]
        if ct[i - 1] - ct[0] < 10.0 or ct[-1] - ct[i] < 14.0:
            continue
        if nc - i < 7:
            continue
        shift = med(bmed[bi:]) - med(bmed[:bi])
        if shift < 0.07:
            continue
        se = scale * math.sqrt(1.0 / i + 1.0 / (nc - i))
        score = shift / max(se, 1e-6)
        if best is None or score > best[0]:
            best = (score, i, shift)
    change = None
    if best is not None and best[0] > 5.0:
        # Localise the onset: first 5-reading window whose median
        # departs from the early baseline and stays departed.
        shift_est = max(end_level - base0, best[2])
        delta = max(0.05, 4 * mad0, 0.10 * shift_est)
        thr = base0 + delta
        onset_i = None
        for i in range(6, nc - 2):
            w = cy[i:i + 5]
            if len(w) < 3 or med(w) <= thr:
                continue
            # departure must be sustained, not a brief transient: the
            # windows 3 and 6 readings later must still be elevated
            # (or the rest of the series, for a change near the end)
            ok = True
            for j in (i + 3, i + 6):
                if j + 2 < nc:
                    if med(cy[j:j + 5]) <= thr:
                        ok = False
                        break
                elif med(cy[i:]) <= base0 + 0.5 * delta:
                    ok = False
                    break
            if ok:
                onset_i = i
                break
        if onset_i is None:
            onset_i = best[1]
        # confirmed-change guards on the localised onset
        pre_n = onset_i
        post_n = nc - onset_i
        if (pre_n >= 6 and post_n >= 7 and onset_i > 0 and
                ct[onset_i - 1] - ct[0] >= 10.0 and
                ct[-1] - ct[onset_i] >= 14.0):
            m1 = base0
            post = cy[onset_i:]
            np = len(post)
            pt = max(1, np // 3)
            p_first = med(post[:pt])
            p_last = med(post[-pt:])
            onset = 0.5 * (ct[onset_i - 1] + ct[onset_i])
            if p_last - m1 < 0.15 and p_first - m1 > 0.15:
                change = ("spike_recovery", onset)
            elif p_last - p_first > 0.12:
                change = ("sustained_rise", onset)
            else:
                change = ("step_stable", onset)
    if change is not None:
        return out(*change)
    # --- 5. Rule C: departure only in the last 2-5 elevated readings ---
    # Elevated tail in the clean series; times from the full active
    # series (glitches kept) per the rule.
    for k in range(2, 6):
        if nc - k < 6:
            continue
        tail = cy[nc - k:]
        pre = cy[:nc - k]
        if med(tail) - med(pre) < 0.15:
            continue
        if min(tail) - med(pre) < 0.05:
            continue
        # the readings just before the tail must still be at baseline:
        # a long plateau ending at the tail is a confirmed change, not C
        prev = cy[max(0, nc - 2 * k):nc - k]
        if prev and med(tail) - med(prev) < 0.15:
            continue
        first_tail_t = ct[nc - k]
        # last pre-departure active timestamp (glitches kept) and first
        # elevated tail active timestamp
        pre_act = [t for t in at if t < first_tail_t]
        tail_act = [t for t in at if t >= first_tail_t]
        if not pre_act or not tail_act:
            continue
        mid = 0.5 * (pre_act[-1] + tail_act[0])
        if at[-1] - mid < 7.0:
            return out("insufficient_data", None)
    return out("no_change", None)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    files = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    for name in files:
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            data = json.loads(fh.read())
        result = classify(data["timestamps"], data["values"])
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps(result) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())

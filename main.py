"""Vibration trend classification and onset estimation.

Reads each .in JSON file from MAKEFUN_INPUT_DIR (default /input) and writes
the matching .out JSON file to MAKEFUN_OUTPUT_DIR (default /output).

Method, in short:
  1. Separate low inactive (floor) readings from active readings by looking
     for a wide gap in the sorted log-values.
  2. Apply the insufficient_data rules A (fewer than 15 active readings)
     and B (active span under 14 days).
  3. Drop isolated glitches, then build an envelope series: at each grid
     time, the 75th percentile of log-values within +-2.5 days. The
     envelope tracks the operating level through daily/weekly cycles and
     recurring operating levels, and resists heavy-tailed noise.
  4. Compare early, late and peak envelope levels to decide between
     sustained_rise, step_stable, spike_recovery and no_change; check the
     tail-departure rule C before settling on no_change. Onset is found
     by anchoring where the envelope reaches halfway to its new level,
     walking back to the departure band of the local pre-change level,
     and refining on the raw readings.

Standard library only, fully deterministic.
"""

import bisect
import json
import math
import os
import sys


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def quantile(xs, q):
    s = sorted(xs)
    if not s:
        return 0.0
    i = min(len(s) - 1, max(0, int(q * len(s))))
    return s[i]


def floor_threshold(values):
    """Return a cutoff: readings below it are inactive floor readings.

    Floor readings form a low cluster separated from operating levels by a
    wide multiplicative gap. We take the widest gap in the sorted values
    (in log space) and accept it as the floor boundary only if the lower
    cluster sits far below the upper cluster's median, which keeps an
    abrupt genuine step from being mistaken for a floor.
    """
    sv = sorted(values)
    n = len(sv)
    if n < 12:
        return 0.0
    best_gap = 0.0
    best_i = -1
    for i in range(n - 1):
        if sv[i] <= 0:
            continue
        gap = math.log(sv[i + 1] / sv[i])
        if gap > best_gap:
            best_gap = gap
            best_i = i
    if best_i < 1 or best_gap < math.log(2.8):
        return 0.0
    upper = sv[best_i + 1:]
    if len(upper) < 10:
        return 0.0
    if sv[best_i] > 0.20 * median(upper):
        return 0.0
    return math.sqrt(sv[best_i] * sv[best_i + 1])


def mark_glitches(t, logv):
    """Flag isolated readings that disagree strongly with their neighbours
    and whose value does not recur nearby (recurring values are cycles or
    operating levels, not glitches)."""
    n = len(logv)
    glitch = [False] * n
    for i in range(n):
        neigh = []
        for j in (i - 2, i - 1, i + 1, i + 2):
            if 0 <= j < n:
                neigh.append(logv[j])
        if len(neigh) < 3:
            continue
        med = median(neigh)
        spread = max(neigh) - min(neigh)
        if abs(logv[i] - med) <= 1.0 or spread >= 0.35:
            continue
        recurs = False
        j = i - 1
        while j >= 0 and t[i] - t[j] <= 2.0 and not recurs:
            if abs(logv[j] - logv[i]) <= 0.35:
                recurs = True
            j -= 1
        j = i + 1
        while j < n and t[j] - t[i] <= 2.0 and not recurs:
            if abs(logv[j] - logv[i]) <= 0.35:
                recurs = True
            j += 1
        if not recurs:
            glitch[i] = True
    return glitch


def rolling_median(xs, half):
    """Centered rolling median over the non-None entries of xs."""
    n = len(xs)
    out = [None] * n
    for i in range(n):
        if xs[i] is None:
            continue
        window = [xs[j] for j in range(max(0, i - half), min(n, i + half + 1))
                  if xs[j] is not None]
        if window:
            out[i] = median(window)
    return out


def classify(t, v):
    n = len(t)
    if n == 0:
        return "insufficient_data", None
    # --- active vs floor -------------------------------------------------
    thr = floor_threshold(v)
    active = [(t[i], v[i]) for i in range(n) if v[i] >= thr] if thr > 0 else list(zip(t, v))
    if len(active) < 15:  # rule A
        return "insufficient_data", None
    at = [p[0] for p in active]
    if at[-1] - at[0] < 14.0:  # rule B
        return "insufficient_data", None

    # --- glitch removal (analysis series; active list keeps timestamps) --
    logv = [math.log(p[1]) for p in active]
    glitch = mark_glitches(at, logv)
    ct = [at[i] for i in range(len(at)) if not glitch[i]]
    cv = [logv[i] for i in range(len(at)) if not glitch[i]]
    if len(ct) < 15 or ct[-1] - ct[0] < 14.0:
        return "insufficient_data", None

    # --- restart-transient masking ---------------------------------------
    # A brief run of readings far above the surrounding level that decays
    # back to it is a restart transient, not a change. Mask such runs from
    # the analysis series so they cannot inflate level estimates. A run
    # that stays up (a genuine step or spike) is never masked.
    def window_stat(t0, t1, q, cap=80):
        a = bisect.bisect_left(ct, t0)
        b = bisect.bisect_right(ct, t1)
        if b - a < 3:
            return None
        step = max(1, (b - a) // cap)
        return quantile(cv[a:b:step], q)

    hot = [False] * len(ct)
    for i in range(len(ct)):
        a = bisect.bisect_left(ct, ct[i] - 6.0)
        b = bisect.bisect_right(ct, ct[i] - 1.5)
        c = bisect.bisect_left(ct, ct[i] + 1.5)
        d = bisect.bisect_right(ct, ct[i] + 6.0)
        if (b - a) + (d - c) >= 3:
            step = max(1, ((b - a) + (d - c)) // 80)
            ref_vals = cv[a:b:step] + cv[c:d:step]
            # envelope reference: cycle peaks are not "hot" against it
            if cv[i] - quantile(ref_vals, 0.75) > 0.25:
                hot[i] = True
    masked = [False] * len(ct)
    i = 0
    while i < len(ct):
        if not hot[i]:
            i += 1
            continue
        j = i
        while j + 1 < len(ct) and hot[j + 1]:
            j += 1
        # never mask a run that reaches the final reading: its decay
        # cannot be observed, and end-of-series departures are rule C's
        # territory, not transient masking's
        if 2 <= j - i + 1 <= 6 and ct[j] - ct[i] <= 2.5 and j < len(ct) - 1:
            run_med = median(cv[i:j + 1])
            after = window_stat(ct[j] + 1.5, ct[j] + 7.5, 0.5)
            before = window_stat(ct[i] - 7.5, ct[i] - 1.5, 0.5)
            sides = [s for s in (after, before) if s is not None]
            if sides and all(s < run_med - 0.2 for s in sides):
                for k in range(i, j + 1):
                    masked[k] = True
        i = j + 1
    if any(masked):
        ct = [ct[i] for i in range(len(ct)) if not masked[i]]
        cv = [cv[i] for i in range(len(cv)) if not masked[i]]
        if len(ct) < 15 or ct[-1] - ct[0] < 14.0:
            return "insufficient_data", None

    span = ct[-1] - ct[0]
    # --- envelope series on a time grid ----------------------------------
    width = min(1.0, max(0.1, span / 400.0))
    nb = int(span / width) + 1
    bt = [ct[0] + (i + 0.5) * width for i in range(nb)]
    env = [None] * nb
    lo_i = 0
    hi_i = 0
    for i in range(nb):
        while lo_i < len(ct) and ct[lo_i] < bt[i] - 2.5:
            lo_i += 1
        while hi_i < len(ct) and ct[hi_i] <= bt[i] + 2.5:
            hi_i += 1
        if hi_i > lo_i:
            env[i] = quantile(cv[lo_i:hi_i], 0.75)
    env_s = rolling_median(env, max(1, int(round(1.0 / width))))

    # --- noise scale from envelope differences at a 3-day lag ------------
    lag = max(1, int(round(3.0 / width)))
    diffs = [abs(env_s[i + lag] - env_s[i]) for i in range(nb - lag)
             if env_s[i] is not None and env_s[i + lag] is not None]
    sigma = 1.4826 * median(diffs) / math.sqrt(2.0) if diffs else 0.03
    delta = min(0.45, max(0.12, 3.0 * sigma))  # level change worth calling real
    delta_small = max(0.06, 2.0 * sigma)       # departure band for onset

    # --- early / late / peak levels --------------------------------------
    edge = min(14.0, max(7.0, 0.2 * span))
    early = [env_s[i] for i in range(nb) if env_s[i] is not None and bt[i] <= ct[0] + edge]
    late = [env_s[i] for i in range(nb) if env_s[i] is not None and bt[i] >= ct[-1] - edge]
    if not early or not late:
        return "insufficient_data", None
    l_early = quantile(early, 0.25)  # low quantile resists start transients
    l_late = median(late)
    peak_vals = [env_s[i] for i in range(nb)
                 if env_s[i] is not None and bt[i] >= ct[0] + 7.0]
    l_peak = max(peak_vals) if peak_vals else l_early

    # forward 3-point medians of the clean series, for onset refinement
    pm = []
    for i in range(len(ct)):
        pm.append(median(cv[i:i + 3]))

    def onset_estimate(anchor_level, long_sustain=False):
        """Anchor where the envelope first reaches anchor_level, walk back
        to the local departure band, then refine on the raw readings: the
        onset reading is the first whose forward median clears the band,
        stays clear for a week, and whose next-5-days median confirms a
        real departure. Falls back to the envelope crossing."""
        anchor = None
        first_cross = None
        for i in range(nb):
            # a confirmed change needs 10+ days of pre-onset readings, so
            # the halfway crossing cannot be in the first 10 days; this
            # also keeps start-of-series transients from anchoring onset.
            # The crossing must also be sustained in the raw readings over
            # the next 7 days, so a restart blip (which the envelope
            # smears over several days) cannot anchor the onset either.
            if bt[i] < ct[0] + 10.0:
                continue
            if env_s[i] is None or env_s[i] <= anchor_level:
                continue
            ka = bisect.bisect_left(ct, bt[i])
            kb = bisect.bisect_right(ct, bt[i] + 7.0)
            ahead = cv[ka:kb]
            if len(ahead) >= 3:
                sustained = median(ahead) > anchor_level - delta_small * 0.5
            else:
                env_ahead = [env_s[j] for j in range(i, nb)
                             if env_s[j] is not None and bt[j] <= bt[i] + 7.0]
                sustained = bool(env_ahead) and \
                    median(env_ahead) > anchor_level - delta_small * 0.5
            if sustained and long_sustain:
                # a lasting change must still be up two weeks later; this
                # rejects correlated-noise excursions as anchors
                env_long = [env_s[j] for j in range(i, nb)
                            if env_s[j] is not None and bt[j] <= bt[i] + 14.0]
                sustained = bool(env_long) and \
                    median(env_long) > anchor_level - delta_small * 0.5
            if sustained:
                anchor = i
                break
            if first_cross is None:
                first_cross = i
        if anchor is None:
            anchor = first_cross
        if anchor is None:
            return ct[0]
        atime = bt[anchor]
        pre = [env_s[i] for i in range(nb) if env_s[i] is not None
               and atime - 45.0 <= bt[i] <= atime - 15.0]
        if len(pre) < 3:
            pre = [env_s[i] for i in range(nb) if env_s[i] is not None
                   and atime - 60.0 <= bt[i] <= atime - 10.0]
        base = quantile(pre, 0.4) if len(pre) >= 3 else l_early
        band = base + delta_small
        i = anchor
        below = 0
        while i > 0:
            prev = env_s[i - 1]
            if prev is not None and prev <= band:
                below += 1
                if below >= 2:
                    break
            else:
                below = 0
            i -= 1
        cross = bt[i]
        thr_pt = base + 0.09
        for j in range(len(ct)):
            if ct[j] < cross - 4.0:
                continue
            if ct[j] > atime + 3.0:
                break
            if pm[j] <= thr_pt:
                continue
            ok = True
            for k in range(j, len(ct)):
                if ct[k] > ct[j] + 7.0:
                    break
                if pm[k] <= thr_pt:
                    ok = False
                    break
            if not ok:
                continue
            window = []
            for k in range(j, len(ct)):
                if ct[k] > ct[j] + 5.0:
                    break
                window.append(cv[k])
            if len(window) >= 2 and median(window) <= base + 0.7 * delta:
                continue
            if len(window) == 1 and window[0] <= base + delta:
                continue
            # walk back over the gentle start of a gradual departure
            k = j
            while k > 0 and ct[j] - ct[k - 1] <= 6.0 and pm[k - 1] > base + 0.08:
                k -= 1
            return ct[k]
        lo = ct[0]
        hi = ct[-1]
        for x in ct:
            if x <= cross:
                lo = x
            else:
                hi = x
                break
        return 0.5 * (lo + hi)

    late_up = l_late - l_early > delta
    peak_up = l_peak - l_early > delta
    recovered = 0.0
    if peak_up and l_peak > l_early:
        recovered = (l_peak - l_late) / (l_peak - l_early)

    label = None
    onset = None
    if late_up and recovered < 0.5:
        onset = onset_estimate(l_early + 0.5 * (l_late - l_early), long_sustain=True)
        post = [(bt[i], env_s[i]) for i in range(nb)
                if env_s[i] is not None and bt[i] >= onset]
        label = "step_stable"
        if len(post) >= 6:
            t0p, t1p = post[0][0], post[-1][0]
            third = (t1p - t0p) / 3.0
            first_third = [x for (tt, x) in post if tt < t0p + third]
            last_third = [x for (tt, x) in post if tt >= t1p - third]
            if first_third and last_third and \
                    median(last_third) - median(first_third) > max(0.18, 6.0 * sigma):
                label = "sustained_rise"
    if label is None and peak_up and recovered >= 0.5:
        # locate the elevated region around the envelope peak; individual
        # cycle peaks elsewhere do not count as elevation
        peak_idx = max((i for i in range(nb)
                        if env_s[i] is not None and bt[i] >= ct[0] + 7.0),
                       key=lambda i: env_s[i], default=None)
        elev = []
        recov = []
        if peak_idx is not None:
            # region bounds at halfway to the peak, so a mostly-recovered
            # spike whose late level sits a little above the early level
            # still ends its region where the elevation ends
            region_thr = l_early + 0.5 * (l_peak - l_early)
            rlo = peak_idx
            while rlo > 0 and env_s[rlo - 1] is not None and \
                    env_s[rlo - 1] > region_thr:
                rlo -= 1
            rhi = peak_idx
            while rhi < nb - 1 and env_s[rhi + 1] is not None and \
                    env_s[rhi + 1] > region_thr:
                rhi += 1
            elev = [ct[i] for i in range(len(ct))
                    if bt[rlo] <= ct[i] <= bt[rhi]
                    and cv[i] > region_thr]
            # a spike must show observed recovery: readings back near the
            # baseline after the elevation ends (a departure that runs to
            # the final reading is rule C territory, not a spike)
            recov = [ct[i] for i in range(len(ct))
                     if ct[i] > bt[rhi] and cv[i] < region_thr]
        if len(elev) >= 3 and elev[-1] - elev[0] >= 2.0 and \
                len(recov) >= 3 and recov[-1] - elev[-1] >= 3.0:
            label = "spike_recovery"
            onset = onset_estimate(l_early + 0.5 * (l_peak - l_early))
    if label is not None:
        onset = min(max(onset, t[0]), t[-1])
        return label, round(float(onset), 4)

    # --- rule C: clear upward departure only at the very end -------------
    tail = []
    for i in range(len(ct) - 1, -1, -1):
        if cv[i] > l_early + delta:
            tail.append(i)
        else:
            break
    tail.reverse()
    if 2 <= len(tail) <= 5 and tail[0] > 0:
        first_tail_t = ct[tail[0]]
        pre = [x for x in at if x < first_tail_t]
        if pre:
            mid = 0.5 * (pre[-1] + first_tail_t)
            if at[-1] - mid < 7.0:
                tail_med = median([cv[i] for i in tail])
                earlier_peak = max(
                    [env_s[i] for i in range(nb)
                     if env_s[i] is not None and bt[i] < first_tail_t - 2.5],
                    default=l_early)
                decaying = cv[tail[-1]] < cv[tail[0]] - 0.1
                if earlier_peak < tail_med - delta * 0.5 and not decaying:
                    return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    for name in names:
        try:
            with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
                data = json.loads(fh.read())
            t = [float(x) for x in data["timestamps"]]
            v = [float(x) for x in data["values"]]
            label, onset = classify(t, v)
        except Exception:
            label, onset = "insufficient_data", None
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w", encoding="utf-8") as fh:
            fh.write(json.dumps({"label": label, "onset_time": onset}) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())

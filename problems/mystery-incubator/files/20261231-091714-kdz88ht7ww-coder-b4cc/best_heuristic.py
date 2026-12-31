"""Humpback Whale Song blind acoustic encoder:
Adaptive spectral whitening + chorus-adaptive hysteresis trough segmentation
+ denoised log-frequency frame sequences + vectorized Sakoe-Chiba DTW dissimilarity
+ Normalized-Cut Spectral Clustering with DTW-Silhouette repertoire selection.
"""
import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.ndimage import gaussian_filter, gaussian_filter1d
from scipy.signal import butter, filtfilt, find_peaks, resample_poly, spectrogram


def _silhouette_from_distance(D: np.ndarray, labels: np.ndarray) -> float:
    uniq = np.unique(labels)
    n = len(D)
    if len(uniq) < 2 or len(uniq) >= n:
        return -1.0
    s_vals = np.empty(n, dtype=np.float64)
    for i in range(n):
        c = labels[i]
        same = labels == c
        cnt = int(np.sum(same))
        if cnt <= 1:
            s_vals[i] = 0.0
            continue
        a = float(np.sum(D[i, same]) / (cnt - 1))
        b = min(float(np.mean(D[i, labels == u])) for u in uniq if u != c)
        denom = max(a, b, 1e-9)
        s_vals[i] = (b - a) / denom
    return float(np.mean(s_vals))


def _pairwise_dtw_cosine(seqs: np.ndarray, band: int = 3) -> np.ndarray:
    """Vectorized Sakoe-Chiba banded DTW on L2-normalized frame sequences (N, T, B)."""
    n, t_len, _ = seqs.shape
    # Cosine frame-to-frame dissimilarity: (N, N, T, T)
    sim = np.einsum("itd,jsd->ijts", seqs, seqs, optimize=True)
    cost = 1.0 - np.clip(sim, -1.0, 1.0)
    dp = np.full((n, n, t_len + 1, t_len + 1), np.inf, dtype=np.float32)
    dp[:, :, 0, 0] = 0.0
    for t1 in range(1, t_len + 1):
        j_lo = max(1, t1 - band)
        j_hi = min(t_len, t1 + band)
        for t2 in range(j_lo, j_hi + 1):
            prev = np.minimum(
                np.minimum(dp[:, :, t1 - 1, t2], dp[:, :, t1, t2 - 1]),
                dp[:, :, t1 - 1, t2 - 1],
            )
            dp[:, :, t1, t2] = cost[:, :, t1 - 1, t2 - 1] + prev
    dm = (dp[:, :, t_len, t_len] / (2.0 * t_len)).astype(np.float64)
    dm = 0.5 * (dm + dm.T)
    np.fill_diagonal(dm, 0.0)
    return dm


class WhaleEncoder:
    def __init__(
        self,
        high_thr_db: float = 11.0,
        low_thr_db: float = 8.0,
        prom_thr_db: float = 5.5,
        min_units: int = 12,
        n_bands: int = 24,
        n_frames_dtw: int = 10,
        dtw_band: int = 3,
        freq_smooth_sigma: float = 0.8,
        dur_weight: float = 0.08,
    ):
        self.high_thr_db = high_thr_db
        self.low_thr_db = low_thr_db
        self.prom_thr_db = prom_thr_db
        self.min_units = min_units
        self.n_bands = n_bands
        self.n_frames_dtw = n_frames_dtw
        self.dtw_band = dtw_band
        self.freq_smooth_sigma = freq_smooth_sigma
        self.dur_weight = dur_weight
        self.dur_var = None

    def _extract_units(self, audio: np.ndarray, sr: int):
        empty_s = np.empty((0, self.n_frames_dtw, self.n_bands), dtype=np.float32)
        empty_d = np.empty((0,), dtype=np.float32)
        if audio is None or len(audio) < 1024 or sr <= 0:
            return empty_s, empty_d

        x = np.asarray(audio, dtype=np.float32)
        if x.ndim > 1:
            x = np.mean(x, axis=1).astype(np.float32)
        if float(np.std(x)) < 1e-8:
            return empty_s, empty_d

        target_sr = 8000
        if sr != target_sr:
            g = int(np.gcd(int(sr), target_sr))
            x = resample_poly(x, target_sr // g, int(sr) // g).astype(np.float32)
            sr = target_sr

        if len(x) < 1024:
            return empty_s, empty_d

        b, a = butter(4, [80.0 / (sr / 2.0), 3800.0 / (sr / 2.0)], btype="band")
        y = filtfilt(b, a, x).astype(np.float32)
        f, t, Sxx = spectrogram(y, fs=sr, nperseg=512, noverlap=384)
        mask = (f >= 80.0) & (f <= 3800.0)
        f = f[mask]
        S = 10.0 * np.log10(Sxx[mask] + 1e-12)
        n_f, n_t = S.shape
        if n_t < 10:
            return empty_s, empty_d
        dt = float(t[1] - t[0]) if len(t) > 1 else 0.016

        # 2D time-frequency smoothing suppresses chi-squared noise spikes and impulsive clicks
        S_sm = gaussian_filter(S, sigma=(0.8, 1.5))

        # Local rolling 20th-percentile per-frequency noise floor (20s window, 2s stride)
        win = max(10, int(round(20.0 / dt)))
        stride = max(1, int(round(2.0 / dt)))
        centers = list(range(0, n_t, stride))
        if centers[-1] != n_t - 1:
            centers.append(n_t - 1)
        bg_pts = np.empty((n_f, len(centers)), dtype=np.float32)
        half = win // 2
        for idx, c in enumerate(centers):
            lo = max(0, c - half)
            hi = min(n_t, c + half + 1)
            bg_pts[:, idx] = np.percentile(S_sm[:, lo:hi], 20, axis=1)

        x_grid = np.arange(n_t, dtype=np.float32)
        c_arr = np.array(centers, dtype=np.float32)
        bg = np.empty_like(S_sm, dtype=np.float32)
        for fi in range(n_f):
            bg[fi] = np.interp(x_grid, c_arr, bg_pts[fi])

        # Spectral whitening + per-frame broadband burst rejection
        D = S_sm - bg
        b_broad = np.percentile(D, 30, axis=0, keepdims=True)
        D_tonal = D - np.maximum(0.0, b_broad)

        # Frame tonal salience envelope (mean of top-4 frequency bins, 40ms smoothed)
        top4 = np.mean(np.sort(D_tonal, axis=0)[-4:, :], axis=0)
        env = gaussian_filter1d(top4, sigma=2.5)

        # Chorus-adaptive hysteresis floor: preserves absolute SNR gate on ambient/noise
        # while preventing continuous chorus/reverb floors from fusing units into giant islands.
        clip_floor = float(np.percentile(env, 10))
        eff_low = max(self.low_thr_db, clip_floor + 2.0)
        eff_high = max(self.high_thr_db, clip_floor + 5.0)

        active = env > eff_low
        raw_segs = []
        i = 0
        min_pk_dist = max(1, int(round(0.26 / dt)))
        while i < n_t:
            if not active[i]:
                i += 1
                continue
            j = i
            while j < n_t and active[j]:
                j += 1
            if float(np.max(env[i:j])) >= eff_high:
                sub = env[i:j]
                pks, _ = find_peaks(
                    sub,
                    height=eff_high,
                    prominence=self.prom_thr_db,
                    distance=min_pk_dist,
                )
                if len(pks) <= 1:
                    raw_segs.append((i, j))
                else:
                    bounds = [0]
                    for p1, p2 in zip(pks[:-1], pks[1:]):
                        trough = int(p1) + int(np.argmin(sub[p1 : p2 + 1]))
                        bounds.append(trough)
                    bounds.append(len(sub))
                    for a0, b0 in zip(bounds[:-1], bounds[1:]):
                        raw_segs.append((i + a0, i + b0))
            i = j

        if not raw_segs:
            return empty_s, empty_d

        edges = np.geomspace(80.0, 3800.0, self.n_bands + 1)
        band_masks = [(f >= edges[k]) & (f <= edges[k + 1]) for k in range(self.n_bands)]

        seqs = []
        log_durs = []
        t_len = self.n_frames_dtw
        for a0, b0 in raw_segs:
            sub_e = env[a0:b0]
            if len(sub_e) == 0:
                continue
            pk_val = float(np.max(sub_e))
            if pk_val < eff_high:
                continue
            trim_thr = max(eff_low, pk_val - 13.0)
            idx_on = np.where(sub_e >= trim_thr)[0]
            if len(idx_on) == 0:
                continue
            s0 = a0 + int(idx_on[0])
            s1 = a0 + int(idx_on[-1]) + 1
            dur = (s1 - s0) * dt
            if not (0.12 <= dur <= 4.5):
                continue

            # Peak-relative linear-dB denoised excess SNR preserves harmonic balance
            seg_raw = D_tonal[:, s0:s1]
            seg_pk = float(np.max(seg_raw))
            floor_db = max(6.0, seg_pk - 16.0)
            seg_W = np.maximum(0.0, seg_raw - floor_db)
            if float(np.sum(seg_W)) < 1e-3:
                continue

            n_fr = s1 - s0
            q_edges = np.linspace(0, n_fr, t_len + 1).astype(int)
            mat = np.zeros((t_len, self.n_bands), dtype=np.float32)
            for ti in range(t_len):
                qs = int(q_edges[ti])
                qe = max(qs + 1, int(q_edges[ti + 1]))
                col = np.mean(seg_W[:, qs:qe], axis=1)
                for bi, bm in enumerate(band_masks):
                    if np.any(bm):
                        mat[ti, bi] = float(np.max(col[bm]))
                if self.freq_smooth_sigma > 0.0:
                    mat[ti] = gaussian_filter1d(mat[ti], sigma=self.freq_smooth_sigma)
                norm = float(np.linalg.norm(mat[ti]))
                if norm > 1e-6:
                    mat[ti] /= norm

            seqs.append(mat)
            log_durs.append(float(np.log(dur + 1e-3)))

        if not seqs:
            return empty_s, empty_d
        return np.stack(seqs).astype(np.float32), np.asarray(log_durs, dtype=np.float32)

    def fit(self, train_clips):
        all_d = []
        for audio, sr in train_clips:
            _, durs = self._extract_units(audio, sr)
            if len(durs) > 0:
                all_d.append(durs)
        if all_d:
            d_all = np.concatenate(all_d)
            self.dur_var = float(np.var(d_all)) + 1e-6

    def encode_sequence(self, audio: np.ndarray, sr: int) -> list[int]:
        seqs, log_durs = self._extract_units(audio, sr)
        n = len(seqs)
        if n < self.min_units:
            return []

        dm = _pairwise_dtw_cosine(seqs, band=self.dtw_band)
        c_var = float(np.var(log_durs))
        denom = float(np.sqrt(0.75 * c_var + 0.25 * self.dur_var)) + 1e-6 if self.dur_var is not None else float(np.sqrt(c_var)) + 1e-6
        dz = (log_durs - float(np.mean(log_durs))) / denom
        dm = dm + self.dur_weight * np.abs(dz[:, None] - dz[None, :])
        np.fill_diagonal(dm, 0.0)

        pos = dm[dm > 0.0]
        if len(pos) == 0:
            return []
        sigma = float(np.median(pos))
        A = np.exp(-(dm ** 2) / (2.0 * sigma * sigma + 1e-9))
        np.fill_diagonal(A, 0.0)
        deg = np.sum(A, axis=1)
        inv_sqrt_deg = 1.0 / np.sqrt(deg + 1e-9)
        L_sym = (A * inv_sqrt_deg[:, None]) * inv_sqrt_deg[None, :]
        L_sym = 0.5 * (L_sym + L_sym.T)
        _, vecs = np.linalg.eigh(L_sym)

        max_k = min(12, max(4, n // 4))
        cand_ks = list(range(4, max_k + 1))
        if not cand_ks:
            return []

        scores = {}
        labels_map = {}
        for k in cand_ks:
            U_sp = vecs[:, -k:].copy()
            U_sp = U_sp / (np.linalg.norm(U_sp, axis=1, keepdims=True) + 1e-9)
            labs = fcluster(linkage(U_sp, method="ward"), t=k, criterion="maxclust") - 1
            labels_map[k] = labs
            scores[k] = _silhouette_from_distance(dm, labs)

        best_k_all = max(cand_ks, key=lambda k: scores[k])
        if scores[best_k_all] >= 0.45:
            chosen_k = best_k_all
        else:
            bio_ks = [k for k in cand_ks if k >= 7]
            chosen_k = max(bio_ks, key=lambda k: scores[k]) if bio_ks else best_k_all
        return [int(x) for x in labels_map[chosen_k]]

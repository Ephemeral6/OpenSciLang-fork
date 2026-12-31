"""Humpback Whale Song blind acoustic encoder:
Adaptive spectral whitening + broadband-suppressed tonal SNR + trough segmentation
+ denoised log-frequency patch/contour embedding + song-adaptive Ward clustering.
"""
import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.cluster.vq import kmeans2, vq
from scipy.ndimage import gaussian_filter, gaussian_filter1d
from scipy.signal import butter, filtfilt, find_peaks, resample_poly, spectrogram
from scipy.spatial.distance import pdist, squareform


def _silhouette_score(X: np.ndarray, labels: np.ndarray) -> float:
    uniq = np.unique(labels)
    n = len(X)
    if len(uniq) < 2 or len(uniq) >= n:
        return -1.0
    D = squareform(pdist(X, metric="euclidean"))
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


class WhaleEncoder:
    def __init__(
        self,
        high_thr_db: float = 11.0,
        low_thr_db: float = 8.0,
        prom_thr_db: float = 6.0,
        min_units: int = 12,
        n_bands: int = 20,
    ):
        self.high_thr_db = high_thr_db
        self.low_thr_db = low_thr_db
        self.prom_thr_db = prom_thr_db
        self.min_units = min_units
        self.n_bands = n_bands
        self.u_mean = None
        self.u_var = None
        self.fallback_centroids = None

    def _extract_unit_features(self, audio: np.ndarray, sr: int):
        if audio is None or len(audio) < 1024 or sr <= 0:
            return np.empty((0, self.n_bands * 4), dtype=np.float32), np.empty((0, 12), dtype=np.float32)

        x = np.asarray(audio, dtype=np.float32)
        if x.ndim > 1:
            x = np.mean(x, axis=1).astype(np.float32)
        if float(np.std(x)) < 1e-8:
            return np.empty((0, self.n_bands * 4), dtype=np.float32), np.empty((0, 12), dtype=np.float32)

        target_sr = 8000
        if sr != target_sr:
            g = int(np.gcd(int(sr), target_sr))
            x = resample_poly(x, target_sr // g, int(sr) // g).astype(np.float32)
            sr = target_sr

        if len(x) < 1024:
            return np.empty((0, self.n_bands * 4), dtype=np.float32), np.empty((0, 12), dtype=np.float32)

        b, a = butter(4, [80.0 / (sr / 2.0), 3800.0 / (sr / 2.0)], btype="band")
        y = filtfilt(b, a, x).astype(np.float32)
        f, t, Sxx = spectrogram(y, fs=sr, nperseg=512, noverlap=384)
        mask = (f >= 80.0) & (f <= 3800.0)
        f = f[mask]
        S = 10.0 * np.log10(Sxx[mask] + 1e-12)
        n_f, n_t = S.shape
        if n_t < 10:
            return np.empty((0, self.n_bands * 4), dtype=np.float32), np.empty((0, 12), dtype=np.float32)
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

        # Hysteresis active region detection + prominence-based trough splitting
        active = env > self.low_thr_db
        raw_segs = []
        i = 0
        min_pk_dist = max(1, int(round(0.28 / dt)))
        while i < n_t:
            if not active[i]:
                i += 1
                continue
            j = i
            while j < n_t and active[j]:
                j += 1
            if float(np.max(env[i:j])) >= self.high_thr_db:
                sub = env[i:j]
                pks, _ = find_peaks(
                    sub,
                    height=self.high_thr_db,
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
            return np.empty((0, self.n_bands * 4), dtype=np.float32), np.empty((0, 12), dtype=np.float32)

        edges = np.geomspace(80.0, 3800.0, self.n_bands + 1)
        band_masks = [(f >= edges[k]) & (f <= edges[k + 1]) for k in range(self.n_bands)]
        log_f = np.log2(f)
        log_nf = float(np.log2(n_f))

        patches = []
        summaries = []
        for a0, b0 in raw_segs:
            sub_e = env[a0:b0]
            if len(sub_e) == 0:
                continue
            pk_val = float(np.max(sub_e))
            if pk_val < self.high_thr_db:
                continue
            # Trim acoustic reverb tails relative to unit peak
            trim_thr = max(self.low_thr_db, pk_val - 14.0)
            idx_on = np.where(sub_e >= trim_thr)[0]
            if len(idx_on) == 0:
                continue
            s0 = a0 + int(idx_on[0])
            s1 = a0 + int(idx_on[-1]) + 1
            dur = (s1 - s0) * dt
            if not (0.12 <= dur <= 4.5):
                continue

            # Peak-relative denoised squared excess SNR (suppresses weak noise speckles)
            seg_raw = D_tonal[:, s0:s1]
            seg_pk = float(np.max(seg_raw))
            floor_db = max(6.0, seg_pk - 18.0)
            seg_W = np.maximum(0.0, seg_raw - floor_db) ** 2
            if float(np.sum(seg_W)) < 1e-3:
                continue

            # Gain-invariant time-normalized log-frequency spectrogram patch (n_bands x 4)
            n_frames = s1 - s0
            q_edges = np.linspace(0, n_frames, 5).astype(int)
            patch = np.zeros((self.n_bands, 4), dtype=np.float32)
            q_cent = []
            for qi in range(4):
                qs = int(q_edges[qi])
                qe = max(qs + 1, int(q_edges[qi + 1]))
                col = np.mean(seg_W[:, qs:qe], axis=1)
                for bi, bm in enumerate(band_masks):
                    if np.any(bm):
                        patch[bi, qi] = float(np.max(col[bm]))
                w = col + 1e-9
                w /= float(np.sum(w))
                q_cent.append(float(np.sum(log_f * w)))

            patch = np.sqrt(patch)
            p_flat = patch.flatten()
            p_norm = p_flat / (float(np.linalg.norm(p_flat)) + 1e-6)

            # Denoised bioacoustic contour & texture descriptors
            spec_mean = np.mean(seg_W, axis=1)
            w_all = spec_mean + 1e-9
            w_all /= float(np.sum(w_all))
            log_cent = float(np.sum(log_f * w_all))
            log_bw = float(np.sqrt(np.sum(((log_f - log_cent) ** 2) * w_all)))
            log_pk = float(log_f[int(np.argmax(spec_mean))])
            spec_ent = float(-np.sum(w_all * np.log2(w_all + 1e-12)) / log_nf)
            slope = q_cent[3] - q_cent[0]
            curv = 0.5 * (q_cent[1] + q_cent[2]) - 0.5 * (q_cent[0] + q_cent[3])
            e_seg = env[s0:s1]
            e_mod = float(np.std(np.diff(e_seg))) if len(e_seg) > 2 else 0.0

            summaries.append(
                [
                    float(np.log(dur + 1e-3)),
                    log_cent,
                    log_bw,
                    log_pk,
                    slope,
                    curv,
                    spec_ent,
                    e_mod,
                    q_cent[0],
                    q_cent[1],
                    q_cent[2],
                    q_cent[3],
                ]
            )
            patches.append(p_norm)

        if not patches:
            return np.empty((0, self.n_bands * 4), dtype=np.float32), np.empty((0, 12), dtype=np.float32)
        return np.vstack(patches).astype(np.float32), np.asarray(summaries, dtype=np.float32)

    def _build_embedding(self, P: np.ndarray, U: np.ndarray, use_clip_norm: bool = True) -> np.ndarray:
        if use_clip_norm and len(U) >= self.min_units:
            c_mean = np.mean(U, axis=0)
            c_var = np.var(U, axis=0)
            if self.u_var is not None:
                denom = np.sqrt(0.75 * c_var + 0.25 * self.u_var) + 1e-6
            else:
                denom = np.sqrt(c_var) + 1e-6
            Un = (U - c_mean) / denom
        else:
            mean = self.u_mean if self.u_mean is not None else np.mean(U, axis=0)
            var = self.u_var if self.u_var is not None else np.var(U, axis=0)
            Un = (U - mean) / (np.sqrt(var) + 1e-6)
        return np.hstack([P * 3.0, Un * 0.5]).astype(np.float32)

    def fit(self, train_clips):
        all_p, all_u = [], []
        for audio, sr in train_clips:
            P, U = self._extract_unit_features(audio, sr)
            if len(P) > 0:
                all_p.append(P)
                all_u.append(U)
        if not all_u:
            return
        P_all = np.vstack(all_p)
        U_all = np.vstack(all_u)
        self.u_mean = np.mean(U_all, axis=0)
        self.u_var = np.var(U_all, axis=0) + 1e-6
        X = self._build_embedding(P_all, U_all, use_clip_norm=False)
        rng = np.random.default_rng(42)
        k = min(8, len(X))
        init = X[rng.choice(len(X), size=k, replace=False)]
        self.fallback_centroids, _ = kmeans2(X, init, minit="matrix", iter=25)

    def encode_sequence(self, audio: np.ndarray, sr: int) -> list[int]:
        P, U = self._extract_unit_features(audio, sr)
        n = len(P)
        if n < self.min_units:
            return []

        X = self._build_embedding(P, U, use_clip_norm=True)
        Z = linkage(X, method="ward")

        max_k = min(12, max(4, n // 4))
        cand_ks = list(range(4, max_k + 1))
        if not cand_ks:
            if self.fallback_centroids is not None:
                Xf = self._build_embedding(P, U, use_clip_norm=False)
                ids, _ = vq(Xf, self.fallback_centroids)
                return [int(x) for x in ids]
            return []

        scores = {}
        labels_map = {}
        for k in cand_ks:
            labs = fcluster(Z, t=k, criterion="maxclust") - 1
            labels_map[k] = labs
            scores[k] = _silhouette_score(X, labs)

        best_k_all = max(cand_ks, key=lambda k: scores[k])
        if scores[best_k_all] >= 0.45:
            # Clean discrete repertoire (e.g. well-separated harmonic/tonal units)
            chosen_k = best_k_all
        else:
            # Continuous biological vocal repertoire: prefer mid-to-fine granularity (7..12)
            bio_ks = [k for k in cand_ks if k >= 7]
            if bio_ks:
                chosen_k = max(bio_ks, key=lambda k: scores[k])
            else:
                chosen_k = best_k_all

        return [int(x) for x in labels_map[chosen_k]]

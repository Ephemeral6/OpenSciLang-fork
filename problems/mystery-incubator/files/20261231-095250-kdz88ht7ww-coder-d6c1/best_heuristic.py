"""Humpback Whale Song blind acoustic encoder:
Zero-padded STFT + adaptive spectral whitening + chorus-adaptive hysteresis trough segmentation
+ duration-safe focal-singer isolation (for wide-SNR chorus recordings)
+ per-frame peak-relative denoised log-frequency sequences + bioacoustic shape descriptors
+ Symmetric Sakoe-Chiba DTW (Cosine + 1D Wasserstein CDF log-frequency transport)
+ Self-Tuning Local-Scale Spectral Clustering with Ward-initialized Spherical K-Means.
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


def _dtw_symmetric_from_cost(cost: np.ndarray, band: int = 3) -> np.ndarray:
    """Vectorized symmetric Sakoe-Chiba banded DTW (2*c diagonal, 1*c warp; exact weight 2*T)."""
    n, _, t_len, _ = cost.shape
    dp = np.full((n, n, t_len + 1, t_len + 1), np.inf, dtype=np.float32)
    dp[:, :, 0, 0] = 0.0
    for t1 in range(1, t_len + 1):
        j_lo = max(1, t1 - band)
        j_hi = min(t_len, t1 + band)
        for t2 in range(j_lo, j_hi + 1):
            c = cost[:, :, t1 - 1, t2 - 1]
            dp[:, :, t1, t2] = np.minimum(
                np.minimum(dp[:, :, t1 - 1, t2] + c, dp[:, :, t1, t2 - 1] + c),
                dp[:, :, t1 - 1, t2 - 1] + 2.0 * c,
            )
    dm = (dp[:, :, t_len, t_len] / (2.0 * t_len)).astype(np.float64)
    dm = 0.5 * (dm + dm.T)
    np.fill_diagonal(dm, 0.0)
    return dm


def _ward_spherical_kmeans(X: np.ndarray, k: int, n_iter: int = 15) -> np.ndarray:
    """Deterministic Ward-initialized Spherical K-Means on row-normalized spectral embeddings."""
    labs = fcluster(linkage(X, method="ward"), t=k, criterion="maxclust") - 1
    for _ in range(n_iter):
        cents = np.zeros((k, X.shape[1]), dtype=np.float64)
        for c in range(k):
            idx = labs == c
            if np.any(idx):
                cents[c] = np.mean(X[idx], axis=0)
        cents /= np.linalg.norm(cents, axis=1, keepdims=True) + 1e-9
        new_labs = np.argmax(X @ cents.T, axis=1)
        if len(np.unique(new_labs)) < k or np.array_equal(new_labs, labs):
            break
        labs = new_labs
    return labs


class WhaleEncoder:
    def __init__(
        self,
        high_thr_db: float = 11.0,
        low_thr_db: float = 8.0,
        prom_thr_db: float = 5.5,
        min_units: int = 12,
        n_bands: int = 28,
        n_frames_dtw: int = 12,
        dtw_band: int = 3,
        freq_smooth_sigma: float = 0.9,
        focal_delta_db: float = 22.0,
        focal_span_trigger_db: float = 24.0,
    ):
        self.high_thr_db = high_thr_db
        self.low_thr_db = low_thr_db
        self.prom_thr_db = prom_thr_db
        self.min_units = min_units
        self.n_bands = n_bands
        self.n_frames_dtw = n_frames_dtw
        self.dtw_band = dtw_band
        self.freq_smooth_sigma = freq_smooth_sigma
        self.focal_delta_db = focal_delta_db
        self.focal_span_trigger_db = focal_span_trigger_db
        self.dur_var = None
        self.aux_var = None

    def _extract_units(self, audio: np.ndarray, sr: int):
        if audio is None or len(audio) < 1024 or sr <= 0:
            return None

        x = np.asarray(audio, dtype=np.float32)
        if x.ndim > 1:
            x = np.mean(x, axis=1).astype(np.float32)
        if float(np.std(x)) < 1e-8:
            return None

        target_sr = 8000
        if sr != target_sr:
            g = int(np.gcd(int(sr), target_sr))
            x = resample_poly(x, target_sr // g, int(sr) // g).astype(np.float32)
            sr = target_sr

        if len(x) < 1024:
            return None

        clip_dur = len(x) / float(sr)
        b, a = butter(4, [80.0 / (sr / 2.0), 3800.0 / (sr / 2.0)], btype="band")
        y = filtfilt(b, a, x).astype(np.float32)
        f, t, Sxx = spectrogram(y, fs=sr, nperseg=512, noverlap=384, nfft=1024)
        mask = (f >= 80.0) & (f <= 3800.0)
        f = f[mask]
        S = 10.0 * np.log10(Sxx[mask] + 1e-12)
        n_f, n_t = S.shape
        if n_t < 10:
            return None
        dt = float(t[1] - t[0]) if len(t) > 1 else 0.016

        # 2D time-frequency smoothing (scaled vertically for 2x zero-padded FFT)
        S_sm = gaussian_filter(S, sigma=(1.6, 1.5))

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

        # Frame tonal salience envelope (mean of top-8 zero-padded bins = top-4 native bins)
        top_k = np.mean(np.sort(D_tonal, axis=0)[-8:, :], axis=0)
        env = gaussian_filter1d(top_k, sigma=2.5)

        # Chorus-adaptive hysteresis floor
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
            return None

        edges = np.geomspace(80.0, 3800.0, self.n_bands + 1)
        band_masks = [(f >= edges[k]) & (f <= edges[k + 1]) for k in range(self.n_bands)]
        b_idx = np.arange(self.n_bands, dtype=np.float32)

        seqs_cos = []
        seqs_cdf = []
        log_durs = []
        pks_out = []
        aux_feats = []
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

            # Per-frame peak-relative denoising: preserves onset/offset contours without zeroing frames
            # and suppresses weaker simultaneous distant-chorus components within each frame.
            seg_raw = D_tonal[:, s0:s1]
            fr_pk = np.max(seg_raw, axis=0, keepdims=True)
            seg_W = np.maximum(0.0, seg_raw - np.maximum(5.0, fr_pk - 14.0))
            if float(np.sum(seg_W)) < 1e-3:
                continue

            n_fr = s1 - s0
            B_raw = np.zeros((n_fr, self.n_bands), dtype=np.float32)
            for bi, bm in enumerate(band_masks):
                if np.any(bm):
                    B_raw[:, bi] = np.max(seg_W[bm, :], axis=0)

            src_t = np.linspace(0, n_fr - 1, t_len)
            if n_fr == 1:
                mat_raw = np.repeat(B_raw, t_len, axis=0)
            else:
                x_old = np.arange(n_fr, dtype=np.float32)
                mat_raw = np.stack(
                    [np.interp(src_t, x_old, B_raw[:, bi]) for bi in range(self.n_bands)],
                    axis=1,
                ).astype(np.float32)

            mat_cos = np.zeros_like(mat_raw)
            mat_cdf = np.zeros_like(mat_raw)
            cents = np.empty(t_len, dtype=np.float32)
            bws = np.empty(t_len, dtype=np.float32)
            ents = np.empty(t_len, dtype=np.float32)

            for ti in range(t_len):
                v = gaussian_filter1d(mat_raw[ti], sigma=self.freq_smooth_sigma)
                norm = float(np.linalg.norm(v))
                if norm > 1e-6:
                    mat_cos[ti] = v / norm
                p = mat_raw[ti] + 1e-9
                p = p / float(np.sum(p))
                mat_cdf[ti] = np.cumsum(p)
                mu = float(np.sum(b_idx * p))
                cents[ti] = mu / self.n_bands
                bws[ti] = float(np.sqrt(np.sum(((b_idx - mu) ** 2) * p))) / self.n_bands
                ents[ti] = float(-np.sum(p * np.log(p + 1e-12)) / np.log(self.n_bands))

            e_sub = env[s0:s1]
            e_norm = (e_sub - float(np.min(e_sub))) / (float(np.max(e_sub) - np.min(e_sub)) + 1e-6)
            e_mod = float(np.std(np.diff(e_norm))) if len(e_norm) > 2 else 0.0
            slope = float(np.polyfit(np.linspace(-1.0, 1.0, t_len), cents, 1)[0])

            seqs_cos.append(mat_cos)
            seqs_cdf.append(mat_cdf)
            log_durs.append(float(np.log(dur + 1e-3)))
            pks_out.append(pk_val)
            aux_feats.append([float(np.mean(bws)), float(np.mean(ents)), slope, e_mod])

        if not seqs_cos:
            return None

        sc = np.stack(seqs_cos).astype(np.float32)
        scdf = np.stack(seqs_cdf).astype(np.float32)
        ld = np.asarray(log_durs, dtype=np.float32)
        pks_arr = np.asarray(pks_out, dtype=np.float32)
        aux = np.asarray(aux_feats, dtype=np.float32)

        # Duration-safe focal-singer isolation when bimodal/wide-SNR chorus pollution is detected
        min_keep = max(16, int(round(0.38 * clip_dur)))
        if len(pks_arr) > min_keep:
            p90 = float(np.percentile(pks_arr, 90))
            p10 = float(np.percentile(pks_arr, 10))
            if (p90 - p10) >= self.focal_span_trigger_db:
                thr = max(eff_high, p90 - self.focal_delta_db)
                keep = pks_arr >= thr
                if int(np.sum(keep)) >= min_keep:
                    sc, scdf, ld, aux = sc[keep], scdf[keep], ld[keep], aux[keep]
                else:
                    top_idx = np.sort(np.argsort(pks_arr)[-min_keep:])
                    sc, scdf, ld, aux = sc[top_idx], scdf[top_idx], ld[top_idx], aux[top_idx]

        return sc, scdf, ld, aux

    def fit(self, train_clips):
        all_d = []
        all_a = []
        for audio, sr in train_clips:
            out = self._extract_units(audio, sr)
            if out is not None and len(out[2]) > 0:
                all_d.append(out[2])
                all_a.append(out[3])
        if all_d:
            self.dur_var = float(np.var(np.concatenate(all_d))) + 1e-6
            self.aux_var = np.var(np.vstack(all_a), axis=0) + 1e-6

    def encode_sequence(self, audio: np.ndarray, sr: int) -> list[int]:
        out = self._extract_units(audio, sr)
        if out is None:
            return []
        sc, scdf, log_durs, aux = out
        n = len(sc)
        if n < self.min_units:
            return []

        # Dual time-frequency DTW: Cosine shape + 1D Wasserstein (CDF L1) pitch-transport
        sim = np.einsum("itd,jsd->ijts", sc, sc, optimize=True)
        cost_cos = 1.0 - np.clip(sim, -1.0, 1.0)
        cost_w1 = np.mean(np.abs(scdf[:, None, :, None, :] - scdf[None, :, None, :, :]), axis=-1)

        dm_cos = _dtw_symmetric_from_cost(cost_cos, band=self.dtw_band)
        dm_w1 = _dtw_symmetric_from_cost(cost_w1, band=self.dtw_band)

        pos_c = dm_cos[dm_cos > 0.0]
        if len(pos_c) == 0:
            return []
        dm_cos /= float(np.median(pos_c)) + 1e-9

        pos_w = dm_w1[dm_w1 > 0.0]
        if len(pos_w) > 0:
            dm_w1 /= float(np.median(pos_w)) + 1e-9

        # Regularized log-duration distance
        c_var = float(np.var(log_durs))
        denom = (
            float(np.sqrt(0.75 * c_var + 0.25 * self.dur_var)) + 1e-6
            if self.dur_var is not None
            else float(np.sqrt(c_var)) + 1e-6
        )
        dz = (log_durs - float(np.mean(log_durs))) / denom
        dm_dur = np.abs(dz[:, None] - dz[None, :])
        pos_d = dm_dur[dm_dur > 0.0]
        if len(pos_d) > 0:
            dm_dur /= float(np.median(pos_d)) + 1e-9

        # Regularized bioacoustic shape descriptors (bandwidth, entropy, FM slope, env modulation)
        a_var = np.var(aux, axis=0)
        a_den = (
            np.sqrt(0.75 * a_var + 0.25 * self.aux_var) + 1e-6
            if self.aux_var is not None
            else np.sqrt(a_var) + 1e-6
        )
        az = (aux - np.mean(aux, axis=0)) / a_den
        dm_aux = np.sqrt(np.mean((az[:, None, :] - az[None, :, :]) ** 2, axis=-1))
        pos_a = dm_aux[dm_aux > 0.0]
        if len(pos_a) > 0:
            dm_aux /= float(np.median(pos_a)) + 1e-9

        dm = 0.45 * dm_cos + 0.25 * dm_w1 + 0.15 * dm_dur + 0.15 * dm_aux
        np.fill_diagonal(dm, 0.0)

        # Self-Tuning Local-Scale Spectral Clustering (Zelnik-Manor & Perona)
        m_nn = min(max(4, n // 8), 7)
        dm_s = np.sort(dm, axis=1)
        sig_i = np.maximum(dm_s[:, min(m_nn, n - 1)], 1e-4)
        A = np.exp(-(dm ** 2) / (sig_i[:, None] * sig_i[None, :] + 1e-9))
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
            labs = _ward_spherical_kmeans(U_sp, k)
            labels_map[k] = labs
            scores[k] = _silhouette_from_distance(dm, labs)

        best_k_all = max(cand_ks, key=lambda k: scores[k])
        if scores[best_k_all] >= 0.48:
            chosen_k = best_k_all
        else:
            bio_ks = [k for k in cand_ks if k >= 7]
            chosen_k = max(bio_ks, key=lambda k: scores[k]) if bio_ks else best_k_all
        return [int(x) for x in labels_map[chosen_k]]

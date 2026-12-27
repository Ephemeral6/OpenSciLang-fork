"""Repair check: how the new hop-search minimum differs from the ice representative (same molecule numbering).
Rotation angles are minimised over the H1/H2 label swap (a pi turn about the body z axis).
usage: python rot_check.py DIR_WITH_ice-150-search_XYZ DIR_WITH_new150_XYZ  > rot.txt"""
import sys
import numpy as np
import w4p

D_OLD, D_NEW = sys.argv[1], sys.argv[2]
SWAP = np.diag([-1.0, -1.0, 1.0])


def angle(Q):
    return np.degrees(np.arccos(np.clip((np.trace(Q) - 1) / 2, -1, 1)))


def donor_pairs(o, R):
    """directed H bonds (donor i, acceptor j): O-O < 3.5 A and H-O...O within 30 deg, independent of H labels"""
    x = w4p.atoms_from_frames(o, R)
    s = set()
    for i in range(len(o)):
        for h in (1, 2):
            for j in range(len(o)):
                if j != i and np.linalg.norm(x[i, 0] - x[j, 0]) < 3.5:
                    a, b = x[i, h] - x[i, 0], x[j, 0] - x[i, 0]
                    if a @ b / np.linalg.norm(a) / np.linalg.norm(b) > np.cos(np.deg2rad(30)):
                        s.add((i, j))
    return s


def contacts(o):
    d = np.linalg.norm(o[:, None] - o[None], axis=2)
    return {(i, j) for i in range(len(o)) for j in range(i + 1, len(o)) if d[i, j] < 3.5}


for m in ['tip4p', 'tip4p-2005', 'tip4p-ice']:
    o1, R1 = w4p.frames_from_atoms(w4p.read_xyz(f'{D_OLD}/{m}-n150-i.xyz')[0][1])
    o2, R2 = w4p.frames_from_atoms(w4p.read_xyz(f'{D_NEW}/new150-{m}.xyz')[0][1])
    raw = np.array([angle(R2[k] @ R1[k].T) for k in range(150)])
    phys = np.array([min(angle(R2[k] @ R1[k].T), angle(R2[k] @ SWAP @ R1[k].T)) for k in range(150)])
    disp = np.linalg.norm(o2 - o1, axis=1)
    hb1, hb2 = donor_pairs(o1, R1), donor_pairs(o2, R2)
    c1, c2 = contacts(o1), contacts(o2)
    # hybrid: old O positions, new orientations after Kabsch alignment of the new O skeleton onto the old one
    a, b = o1 - o1.mean(0), o2 - o2.mean(0)
    U, _, Vt = np.linalg.svd(b.T @ a)
    Q = (U @ np.diag([1, 1, np.sign(np.linalg.det(U @ Vt))]) @ Vt).T
    e1, e2 = w4p.energy(o1, R1, m), w4p.energy(o2, R2, m)
    eh = w4p.energy(o1, np.einsum('ij,njk->nik', Q, R2), m)
    print(f'{m}: E_new-E_old {e2 - e1:+.4f}; O moved >0.5 A: {list(np.where(disp > 0.5)[0])}')
    print(f'  rotation >30 deg, H labels fixed: {int((raw > 30).sum())}; minimised over H swap: {int((phys > 30).sum())} '
          f'molecules {list(np.where(phys > 30)[0])} angles {np.round(phys[phys > 30], 1).tolist()}')
    print(f'  directed H bonds old {len(hb1)} new {len(hb2)}, lost {sorted(hb1 - hb2)} gained {sorted(hb2 - hb1)}')
    print(f'  O-O contacts <3.5 A lost {sorted(c1 - c2)} gained {sorted(c2 - c1)}')
    for i, j in sorted((c1 ^ c2)):
        print(f'    O{i}-O{j}: {np.linalg.norm(o1[i] - o1[j]):.3f} -> {np.linalg.norm(o2[i] - o2[j]):.3f} A')
    print(f'  hybrid (old O, aligned new orientations) minus old: {eh - e1:+.2f} kJ/mol')

"""Direct hydrogen bond versus water bridge on the existing 50 ns trajectories.

Four labels per frame: direct only, water only, both, neither. Water identity
uses the same 0.32 nm pair cutoff as analyze_contacts.py. This does not extend
the simulations and does not treat a water bridge as an energy compensation.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

import analyze_contacts as ac

RUN = ac.RUN
OUT = Path(__file__).resolve().parent
CONTACTS = (
    ("amine_asp121", "amine_n", "asp121_od"),
    ("oab_ser211", "phenol_oab", "ser211_og"),
    ("oac_ser215", "phenol_oac", "ser215_og"),
)
DT_NS = 0.01
STATE_NAME = ("neither", "direct", "water", "both")
COLORS = {
    "neither": (224, 224, 224),
    "direct": (0, 114, 178),
    "water": (213, 94, 0),
    "both": (0, 158, 115),
}


def residue_atoms(topology, resname, resid):
    found = {}
    for atom in topology.atoms:
        residue = atom.residue
        if residue.name == resname and int(residue.resSeq) == resid:
            found[atom.name] = atom.index
    return found


def dihedral(points):
    a, b, c, d = points
    b0 = a - b
    b1 = c - b
    b2 = d - c
    norm = np.linalg.norm(b1, axis=1)
    b1 = b1 / norm[:, None]
    v = b0 - np.sum(b0 * b1, axis=1)[:, None] * b1
    w = b2 - np.sum(b2 * b1, axis=1)[:, None] * b1
    x = np.sum(v * w, axis=1)
    y = np.sum(np.cross(b1, v) * w, axis=1)
    return np.degrees(np.arctan2(y, x))


def imaged(xyz, anchor, lengths):
    delta = xyz - anchor[:, None, :]
    box = np.asarray(lengths, dtype=float)[:, None, :]
    return xyz - np.rint(delta / box) * box


def pair_distances(water_xyz, target_xyz, lengths):
    delta = water_xyz - target_xyz[:, None, :]
    box = np.asarray(lengths, dtype=float)[:, None, :]
    delta = delta - box * np.rint(delta / box)
    return np.linalg.norm(delta, axis=2)


def water_detail(xyz, waters, ligand_atom, acceptors, lengths, residue_ids):
    n_frames = xyz.shape[0]
    closest = np.full(n_frames, -1, dtype=np.int32)
    closest_sum = np.full(n_frames, np.inf)
    counts = np.zeros(len(waters), dtype=np.int16)
    present = np.zeros((n_frames, len(waters)), dtype=bool)
    ligand_xyz = xyz[:, ligand_atom, :]
    chunk = 2000
    for start in range(0, len(waters), chunk):
        stop = min(start + chunk, len(waters))
        chosen = waters[start:stop]
        ligand_distance = pair_distances(xyz[:, chosen, :], ligand_xyz, lengths)
        near_acceptor = np.zeros(ligand_distance.shape, dtype=bool)
        best_acceptor = np.full(ligand_distance.shape, np.inf)
        for acceptor in acceptors:
            acceptor_distance = pair_distances(xyz[:, chosen, :], xyz[:, acceptor, :], lengths)
            near_acceptor |= acceptor_distance <= ac.WATER_NM
            best_acceptor = np.minimum(best_acceptor, acceptor_distance)
        ok = (ligand_distance <= ac.WATER_NM) & near_acceptor
        present[:, start:stop] = ok
        counts[start:stop] = ok.sum(axis=0)
        pair_sum = np.where(ok, ligand_distance + best_acceptor, np.inf)
        local = np.argmin(pair_sum, axis=1)
        local_sum = pair_sum[np.arange(n_frames), local]
        better = local_sum < closest_sum
        closest[better] = start + local[better]
        closest_sum[better] = local_sum[better]
    bridge = closest >= 0
    return bridge, closest, counts, present, residue_ids


def runs(mask):
    if not np.any(mask):
        return []
    padded = np.concatenate([[False], mask, [False]])
    edges = np.diff(padded.astype(np.int8))
    starts = np.flatnonzero(edges == 1)
    stops = np.flatnonzero(edges == -1)
    return list(zip(starts.tolist(), (stops - starts).tolist()))


def state_summary(direct, bridge):
    labels = np.zeros(direct.shape[0], dtype=np.int8)
    labels[direct & ~bridge] = 1
    labels[~direct & bridge] = 2
    labels[direct & bridge] = 3
    changes = int(np.sum(labels[1:] != labels[:-1]))
    segments = {}
    for code, name in enumerate(STATE_NAME):
        found = runs(labels == code)
        lengths = [length for _, length in found]
        segments[name] = {
            "frames": int(np.sum(labels == code)),
            "occupancy": float(np.mean(labels == code)),
            "segments": len(found),
            "longest_ns": round(max(lengths, default=0) * DT_NS, 3),
        }
    return labels, changes, segments


def water_summary(closest, counts, residue_ids, bridge):
    total = int(np.sum(bridge))
    order = np.argsort(counts)[::-1]
    top = []
    for index in order[:5]:
        if counts[index] == 0:
            break
        mask = closest == index
        stayed = runs(mask)
        top.append({
            "residue": int(residue_ids[index]),
            "frames": int(counts[index]),
            "closest_frames": int(np.sum(mask)),
            "longest_closest_ns": round(max((length for _, length in stayed), default=0) * DT_NS, 3),
        })
    active = np.flatnonzero(counts > 0)
    longest_any = 0.0
    for index in active:
        mask = closest == index
        longest_any = max(longest_any, max((length for _, length in runs(mask)), default=0))
    identity_changes = 0
    previous = -1
    for frame, current in enumerate(closest):
        if current < 0:
            previous = -1
            continue
        if previous >= 0 and current != previous:
            identity_changes += 1
        previous = current
    return {
        "bridge_frames": total,
        "unique_waters": int(len(active)),
        "waters_at_least_0.5ns": int(np.sum(counts >= 50)),
        "top_water_fraction_of_bridge_frames": (
            None if total == 0 else round(float(counts[order[0]] / total), 3)
        ),
        "longest_closest_stay_ns": round(longest_any * DT_NS, 3),
        "closest_water_switches": identity_changes,
        "top": top,
    }


def phenol_angle(xyz, oxygen, hydrogen, acceptor, lengths):
    local = imaged(xyz[:, [oxygen, hydrogen, acceptor], :], xyz[:, oxygen, :], lengths)
    first = local[:, 1, :] - local[:, 0, :]
    second = local[:, 2, :] - local[:, 0, :]
    cosine = np.sum(first * second, axis=1) / (
        np.linalg.norm(first, axis=1) * np.linalg.norm(second, axis=1)
    )
    return np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))


def sidechain_chi1(xyz, atoms, lengths):
    local = imaged(xyz[:, [atoms["N"], atoms["CA"], atoms["CB"], atoms["OG"]], :], xyz[:, atoms["CA"], :], lengths)
    return dihedral([local[:, i, :] for i in range(4)])


def circular_median(values):
    if len(values) == 0:
        return None
    angles = np.radians(values)
    order = np.argsort(np.arctan2(np.sin(angles), np.cos(angles)))
    return round(float(values[order[len(order) // 2]]), 1)


def analyze_replicate(seed, topology, selections):
    path = RUN / f"rep_{seed}" / "production.dcd"
    trajectory = ac.md.load(str(path), top=topology)
    lengths = trajectory.unitcell_lengths
    if not np.allclose(trajectory.unitcell_angles, 90.0, atol=0.001):
        raise ValueError(f"{seed} is not orthorhombic")
    xyz = trajectory.xyz
    waters = np.array(selections["water_o"], dtype=int)
    residue_ids = np.array([topology.atom(int(index)).residue.resSeq for index in waters])
    ser211 = residue_atoms(topology, "SER", 211)
    ser215 = residue_atoms(topology, "SER", 215)
    oab = selections["phenol_oab"][0]
    oac = selections["phenol_oac"][0]
    oab_h = ac.bonded_hydrogens(topology, oab)
    oac_h = ac.bonded_hydrogens(topology, oac)
    assert len(oab_h) == 1 and len(oac_h) == 1
    chi_oab = sidechain_chi1(xyz, ser211, lengths)
    angle_oab = phenol_angle(xyz, oab, oab_h[0], ser211["OG"], lengths)
    result = {"frames": int(trajectory.n_frames)}
    series = {}
    for name, ligand_key, acceptor_key in CONTACTS:
        ligand = selections[ligand_key][0]
        acceptors = selections[acceptor_key]
        hydrogens = ac.bonded_hydrogens(topology, ligand)
        direct = ac.hbond_frames(xyz, ligand, hydrogens, acceptors, lengths)
        bridge, closest, counts, _, _ = water_detail(
            xyz, waters, ligand, acceptors, lengths, residue_ids
        )
        labels, changes, segments = state_summary(direct, bridge)
        block = {
            "switches": changes,
            "states": segments,
            "waters": water_summary(closest, counts, residue_ids, bridge),
        }
        if name == "oab_ser211":
            for code, label in enumerate(STATE_NAME):
                chosen = labels == code
                block["states"][label]["ser211_chi1_median_deg"] = circular_median(chi_oab[chosen])
                block["states"][label]["phenol_OH_to_OG_angle_median_deg"] = (
                    None if not np.any(chosen) else round(float(np.median(angle_oab[chosen])), 1)
                )
        series[name] = labels
        result[name] = block
        print(seed, name, {k: segments[k]["frames"] for k in STATE_NAME}, "switches", changes, flush=True)
    del trajectory
    return result, series, chi_oab, angle_oab


def draw(all_series):
    width = 1000
    row_h = 28
    seed_h = 20
    gap = 10
    label_w = 168
    legend_h = 36
    contacts = [name for name, _, _ in CONTACTS]
    height = legend_h + len(ac.SEEDS) * (seed_h + len(contacts) * row_h + gap) + 28
    image = Image.new("RGB", (label_w + width + 20, height), "white")
    draw = ImageDraw.Draw(image)
    font = ImageFont.truetype(r"C:\Windows\Fonts\arial.ttf", 15)
    x0 = label_w
    for index, name in enumerate(STATE_NAME):
        draw.rectangle((20 + index * 170, 8, 44 + index * 170, 24), fill=COLORS[name])
        draw.text((50 + index * 170, 8), name, fill=(20, 20, 20), font=font)
    y = legend_h
    for seed in ac.SEEDS:
        draw.text((8, y), str(seed), fill=(20, 20, 20), font=font)
        y += seed_h
        for name in contacts:
            labels = all_series[str(seed)][name]
            span = max(len(labels) - 1, 1)
            for frame, label in enumerate(labels):
                left = x0 + int(frame / span * (width - 1))
                right = x0 + int((frame + 1) / span * (width - 1))
                draw.rectangle((left, y, max(right, left + 1), y + row_h - 4), fill=COLORS[STATE_NAME[int(label)]])
            draw.text((8, y + 4), name, fill=(80, 80, 80), font=font)
            y += row_h
        y += gap
    draw.text((x0, y), "0 ns", fill=(20, 20, 20), font=font)
    draw.text((x0 + width - 40, y), "50 ns", fill=(20, 20, 20), font=font)
    image.save(OUT / "water_states.png", dpi=(160, 160))


def main():
    selections = json.loads((RUN / "selections.json").read_text(encoding="utf-8"))
    reference = ac.md.load(str(RUN / "solvated.pdb"))
    summary = {}
    all_series = {}
    geometry = {}
    for seed in ac.SEEDS:
        result, series, chi, angle = analyze_replicate(seed, reference.topology, selections)
        summary[str(seed)] = result
        all_series[str(seed)] = {name: labels.astype(np.int8) for name, labels in series.items()}
        geometry[str(seed)] = {
            "ser211_chi1_deg": np.round(chi, 1),
            "oab_phenol_angle_deg": np.round(angle, 1),
        }
        print(json.dumps(result["oab_ser211"]["waters"], indent=2), flush=True)
    (OUT / "water_states.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    np.savez_compressed(
        OUT / "water_states_frames.npz",
        **{f"{seed}_{name}": all_series[str(seed)][name] for seed in ac.SEEDS for name in all_series[str(ac.SEEDS[0])]},
        **{f"{seed}_chi1": geometry[str(seed)]["ser211_chi1_deg"] for seed in ac.SEEDS},
        **{f"{seed}_phenol": geometry[str(seed)]["oab_phenol_angle_deg"] for seed in ac.SEEDS},
    )
    draw(all_series)
    print("wrote", OUT / "water_states.json", flush=True)


if __name__ == "__main__":
    main()

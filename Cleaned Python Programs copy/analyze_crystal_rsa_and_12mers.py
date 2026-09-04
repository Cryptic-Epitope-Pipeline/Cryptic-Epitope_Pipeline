#!/usr/bin/env python3
"""
analyze_crystal_rsa_and_12mers.py
Author: Cryptic Therapeutics, LLC

Multi-Track Structural Analysis:
1. Sequence Ruler (Numbers + Ticks).
2. Amino Acid Sequence with AF2 displacement highlights.
3. Crystal Structure Coverage Line (Solid Green).
4. Solvent Accessibility Line (Solid Blue for Buried <20% RSA vs Orange for Exposed).
5. Primary Tag Swap Recommendation (12-AA Boxed Hotspot Window with Tag Name + Sequence).
6. Secondary Tag Swap Recommendation (12-AA Boxed Hotspot Window with Tag Name + Sequence).
7. Master 12-Mer Candidate Catalog with Primary/Secondary Tag Badges.
"""

import os
import sys
import re
import warnings
import urllib3
import requests
import numpy as np

urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)
warnings.filterwarnings('ignore')

from Bio.PDB import PDBParser, Superimposer, ShrakeRupley, Polypeptide

# Theoretical Maximum Accessible Surface Area (Tien et al. 2013 PLoS ONE)
MAX_SASA_TIEN = {
    'ALA': 121.0, 'ARG': 265.0, 'ASN': 187.0, 'ASP': 187.0, 'CYS': 148.0,
    'GLU': 214.0, 'GLN': 214.0, 'GLY': 97.0,  'HIS': 216.0, 'ILE': 195.0,
    'LEU': 191.0, 'LYS': 230.0, 'MET': 224.0, 'PHE': 228.0, 'PRO': 154.0,
    'SER': 143.0, 'THR': 163.0, 'TRP': 264.0, 'TYR': 255.0, 'VAL': 165.0
}

THREE_TO_ONE = {
    'ALA': 'A', 'CYS': 'C', 'ASP': 'D', 'GLU': 'E', 'PHE': 'F',
    'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LYS': 'K', 'LEU': 'L',
    'MET': 'M', 'ASN': 'N', 'PRO': 'P', 'GLN': 'Q', 'ARG': 'R',
    'SER': 'S', 'THR': 'T', 'VAL': 'V', 'TRP': 'W', 'TYR': 'Y'
}

class AtomMock:
    def __init__(self, coord):
        self.coord = np.array(coord, dtype=np.float64)
    def get_coord(self):
        return self.coord
    def get_vector(self):
        class Vec:
            def __init__(self, c): self.c = c
            def get_array(self): return self.c
        return Vec(self.coord)
    def transform(self, rot, tran):
        self.coord = np.dot(self.coord, rot) + tran

def recommend_top_two_tags(seq, ss_str, exposure_pct):
    """
    Evaluates 12-mer sequence, secondary structure, and exposure to return 
    the TOP TWO tag swap options with matching CSS badge styles.
    """
    h_count = ss_str.count('H')
    b_count = ss_str.count('B')
    valid_len = len(ss_str.replace('-', ''))
    
    struct_type = "Loop"
    if valid_len > 0:
        if h_count / valid_len >= 0.35:
            struct_type = "Helix"
        elif b_count / valid_len >= 0.25:
            struct_type = "Sheet"
            
    seq_upper = seq.upper()
    acidic_count = seq_upper.count('D') + seq_upper.count('E')
    is_acidic = (acidic_count / len(seq)) >= 0.18 if len(seq) > 0 else False
    has_proline = ('P' in seq_upper)
    
    # Selection Matrix
    if struct_type == "Helix":
        primary = ("ALFA: SRLEEELRRRLTE", "tag-alfa")
        secondary = ("c-Myc: EQKLISEEDL", "tag-cmyc") if is_acidic else ("HA: YPYDVPDYA", "tag-ha")
    elif struct_type == "Sheet":
        if exposure_pct >= 20:
            primary = ("Spot: PDRVRAVSHWSS", "tag-spot")
            secondary = ("Strep II: WSHPQFEK", "tag-strep")
        else:
            primary = ("Strep II: WSHPQFEK", "tag-strep")
            secondary = ("Spot: PDRVRAVSHWSS", "tag-spot")
    else: # Loop / Flexible Turn
        if is_acidic or has_proline:
            primary = ("V5: GKPIPNPLLGLDST", "tag-v5")
            secondary = ("FLAG: DYKDDDDK", "tag-flag") if exposure_pct > 25 else ("HA: YPYDVPDYA", "tag-ha")
        else:
            if exposure_pct >= 25:
                primary = ("FLAG: DYKDDDDK", "tag-flag")
                secondary = ("V5: GKPIPNPLLGLDST", "tag-v5")
            else:
                primary = ("HA: YPYDVPDYA", "tag-ha")
                secondary = ("Spot: PDRVRAVSHWSS", "tag-spot")
                
    return primary, secondary, struct_type

def calculate_hydrophobicity(seq):
    hydrophobic = ['A', 'V', 'I', 'L', 'M', 'F', 'Y', 'W']
    count = sum(1 for aa in seq.upper() if aa in hydrophobic)
    pct = (count / len(seq)) * 100 if len(seq) > 0 else 0
    if pct > 50: return "Hydrophobic"
    elif pct < 30: return "Hydrophilic"
    else: return "Mixed"

def compute_crystal_rsa_and_coords(pdb_path):
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure('cryst', pdb_path)
    
    sr = ShrakeRupley()
    try:
        sr.compute(struct, level="R")
    except Exception:
        pass
        
    chains_data = {}
    
    for model in struct:
        for chain in model:
            seq = []
            rsa_list = []
            ca_atoms = []
            res_indices = []
            raw_ca = []
            
            for res in chain:
                if Polypeptide.is_aa(res) and 'CA' in res:
                    rname = res.get_resname().strip()
                    if rname in THREE_TO_ONE:
                        aa = THREE_TO_ONE[rname]
                        max_sasa = MAX_SASA_TIEN.get(rname, 200.0)
                        sasa = getattr(res, 'sasa', 0.0)
                        rsa = min(100.0, max(0.0, (sasa / max_sasa) * 100.0))
                        
                        seq.append(aa)
                        rsa_list.append(rsa)
                        ca_atoms.append(AtomMock(res['CA'].get_coord()))
                        raw_ca.append(res['CA'].get_vector())
                        res_indices.append(res.id[1])
                        
            n_res = len(raw_ca)
            raw_ss = ["L"] * n_res
            for idx in range(n_res):
                is_helix = False
                if idx + 3 < n_res and (raw_ca[idx] - raw_ca[idx+3]).norm() < 6.2: is_helix = True
                if idx - 3 >= 0 and (raw_ca[idx] - raw_ca[idx-3]).norm() < 6.2: is_helix = True
                
                is_sheet = False
                if idx + 2 < n_res:
                    d2 = (raw_ca[idx] - raw_ca[idx+2]).norm()
                    d3 = (raw_ca[idx] - raw_ca[idx+3]).norm() if idx + 3 < n_res else 9.0
                    if d2 > 6.0 and d3 > 7.5: is_sheet = True
                
                if is_helix: raw_ss[idx] = "H"
                elif is_sheet: raw_ss[idx] = "B"
                
            smoothed_ss = ["L"] * n_res
            for idx in range(n_res):
                char = raw_ss[idx]
                if char == "H":
                    neighbors_h = sum(1 for offset in [-2, -1, 1, 2] if 0 <= idx+offset < n_res and raw_ss[idx+offset] == "H")
                    smoothed_ss[idx] = "H" if neighbors_h >= 2 else "L"
                elif char == "B":
                    neighbors_b = sum(1 for offset in [-1, 1] if 0 <= idx+offset < n_res and raw_ss[idx+offset] == "B")
                    smoothed_ss[idx] = "B" if neighbors_b >= 1 else "L"
            
            if len(seq) >= 12:
                chains_data[chain.id] = {
                    'seq': "".join(seq),
                    'rsa': rsa_list,
                    'ca': ca_atoms,
                    'ss': "".join(smoothed_ss),
                    'res_nums': res_indices
                }
        break
        
    return chains_data

def fast_parse_af2(pdb_path):
    if not os.path.exists(pdb_path):
        return "", []
    
    seq = []
    ca_atoms = []
    with open(pdb_path, 'r', errors='ignore') as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                rname = line[17:20].strip()
                if rname in THREE_TO_ONE:
                    try:
                        x = float(line[30:38])
                        y = float(line[38:46])
                        z = float(line[46:54])
                        seq.append(THREE_TO_ONE[rname])
                        ca_atoms.append(AtomMock([x, y, z]))
                    except ValueError:
                        continue
    return "".join(seq), ca_atoms

def local_align_and_shift(af2_seq, af2_ca, cryst_seq, cryst_ca):
    if not af2_seq or not af2_ca or not cryst_seq or not cryst_ca:
        return [0.0] * len(cryst_seq), 0.0

    mapping = {}
    if cryst_seq in af2_seq:
        start_idx = af2_seq.find(cryst_seq)
        mapping = {i: start_idx + i for i in range(len(cryst_seq))}
    else:
        for i in range(len(cryst_seq) - 11):
            sub = cryst_seq[i:i+12]
            pos = af2_seq.find(sub)
            if pos != -1:
                for k in range(12):
                    mapping[i + k] = pos + k

    if len(mapping) < 5:
        return [0.0] * len(cryst_seq), 0.0

    af2_matched = [af2_ca[af_i] for c_i, af_i in mapping.items() if af_i < len(af2_ca) and c_i < len(cryst_ca)]
    cryst_matched = [cryst_ca[c_i] for c_i, af_i in mapping.items() if af_i < len(af2_ca) and c_i < len(cryst_ca)]

    if len(af2_matched) < 5:
        return [0.0] * len(cryst_seq), 0.0

    super_imposer = Superimposer()
    super_imposer.set_atoms(cryst_matched, af2_matched)
    super_imposer.apply(af2_ca)

    shifts = []
    for c_i in range(len(cryst_seq)):
        if c_i in mapping and mapping[c_i] < len(af2_ca) and c_i < len(cryst_ca):
            af_i = mapping[c_i]
            d = np.linalg.norm(cryst_ca[c_i].get_coord() - af2_ca[af_i].get_coord())
            shifts.append(float(d))
        else:
            shifts.append(0.0)

    return shifts, float(super_imposer.rms)

def compute_12mer_windows(cryst_seq, rsa_list, shifts_list, ss_str, res_nums):
    windows = []
    w_size = 12
    n = len(cryst_seq)
    
    for i in range(n - w_size + 1):
        w_seq = cryst_seq[i:i+w_size]
        w_ss = ss_str[i:i+w_size]
        w_rsa = float(np.mean(rsa_list[i:i+w_size]))
        w_shift = float(np.max(shifts_list[i:i+w_size]))
        start_res = res_nums[i]
        end_res = res_nums[i+w_size-1]
        
        is_goldilocks = (15.0 <= w_rsa <= 30.0)
        tag1, tag2, struct_desc = recommend_top_two_tags(w_seq, w_ss, w_rsa)
        hydro_profile = calculate_hydrophobicity(w_seq)
        
        windows.append({
            'idx': i,
            'start_res': start_res,
            'end_res': end_res,
            'seq': w_seq,
            'mean_rsa': w_rsa,
            'max_shift': w_shift,
            'is_goldilocks': is_goldilocks,
            'tag1': tag1,
            'tag2': tag2,
            'struct_desc': struct_desc,
            'hydro': hydro_profile
        })
        
    return windows

def generate_expanded_html_report(gene, pdb_id, chain_id, cryst_seq, rsa_list, shifts_list, 
                                  res_nums, windows, overall_rmsd, cryst_path, af2_path, out_html):
    total_len = len(cryst_seq)
    chunk_size = 60
    goldilocks_count = sum(1 for w in windows if w['is_goldilocks'])
    
    # Map distinct Goldilocks windows (15-30% mean RSA) for non-overlapping tag display
    goldilocks_windows = [w for w in windows if w['is_goldilocks']]
    goldilocks_windows.sort(key=lambda x: x['max_shift'], reverse=True)
    
    distinct_windows = []
    for w in goldilocks_windows:
        if not any(abs(w['idx'] - dw['idx']) < 12 for dw in distinct_windows):
            distinct_windows.append(w)

    html = f"""<!DOCTYPE html>
<html>
<head>
<meta charset="UTF-8">
<title>{gene} ({pdb_id}) - Crystal Structure RSA & 12-Mer Sliding Window Analysis</title>
<style>
    body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; margin: 30px; background-color: #0f172a; color: #e2e8f0; }}
    .card {{ background: #1e293b; border-radius: 10px; padding: 30px; box-shadow: 0 8px 24px rgba(0,0,0,0.3); border: 1px solid #334155; margin-bottom: 25px; }}
    h1 {{ color: #38bdf8; margin-top: 0; font-size: 24px; }}
    h2 {{ color: #94a3b8; font-size: 18px; margin-top: 25px; border-bottom: 1px solid #334155; padding-bottom: 8px; }}
    .badge {{ display: inline-block; padding: 6px 14px; background: #0ea5e9; color: white; border-radius: 20px; font-weight: 600; font-size: 13px; margin-right: 8px; margin-bottom: 8px; }}
    .badge-gold {{ background: #10b981; color: white; }}
    
    .metadata-box {{ background: #0f172a; border-left: 4px solid #38bdf8; padding: 15px; border-radius: 4px; font-family: monospace; font-size: 13px; margin: 20px 0; line-height: 1.6; color: #94a3b8; }}
    .metadata-box strong {{ color: #f8fafc; }}
    
    .legend {{ display: flex; flex-wrap: wrap; gap: 20px; margin: 20px 0; font-size: 13px; background: #0f172a; padding: 15px; border-radius: 6px; }}
    .legend-item {{ display: flex; align-items: center; gap: 8px; }}
    .box {{ width: 18px; height: 16px; display: inline-block; border-radius: 3px; text-align: center; font-size: 11px; line-height: 16px; }}
    
    /* Rigid Two-Column Grid */
    .sequence-block {{ 
        background: #090d16; padding: 25px; border-radius: 8px; border: 1px solid #334155; 
        font-family: "SFMono-Regular", Menlo, Monaco, Consolas, "Courier New", monospace; font-size: 14px;
        overflow-x: auto; white-space: pre; line-height: 1.4; margin-bottom: 25px;
    }}
    .track-row {{ display: flex; align-items: center; margin-bottom: 2px; }}
    .track-label {{ width: 230px; min-width: 230px; color: #94a3b8; font-weight: 700; font-size: 12px; }}
    .track-content {{ display: flex; position: relative; }}
    .track-content span {{
        display: inline-block;
        width: 15px;
        text-align: center;
        box-sizing: border-box;
    }}
    
    .ruler-num {{ color: #64748b; font-weight: 500; }}
    .ruler-tick {{ color: #475569; }}
    .seq-row {{ font-weight: 700; }}
    
    /* Dedicated Coverage and Accessibility Lines */
    .line-coverage {{ background-color: #10b981; height: 4px; border-radius: 2px; }}
    .line-buried {{ background-color: #3b82f6; height: 4px; border-radius: 2px; }}
    .line-exposed {{ background-color: #f97316; height: 4px; border-radius: 2px; }}
    
    /* Highlight classes for sequence letters */
    .shift-moderate {{ background-color: #facc15; color: #000; border-radius: 2px; }}
    .shift-high {{ background-color: #ef4444; color: #fff; border-radius: 2px; font-weight: 800; }}

    /* 12-AA Boxed Tag Badges (Hotspot Window) */
    .tag-box {{
        display: inline-flex;
        align-items: center;
        justify-content: center;
        font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, monospace;
        font-size: 11px;
        font-weight: 700;
        border-radius: 4px;
        white-space: nowrap;
        overflow: hidden;
        text-overflow: ellipsis;
        box-sizing: border-box;
        border: 1px solid transparent;
    }}
    .tag-alfa {{ background: #4c1d95; color: #e9d5ff; border-color: #7e22ce; }}
    .tag-flag {{ background: #7c2d12; color: #ffedd5; border-color: #ea580c; }}
    .tag-ha {{ background: #1e3a8a; color: #dbeafe; border-color: #3b82f6; }}
    .tag-v5 {{ background: #064e3b; color: #d1fae5; border-color: #10b981; }}
    .tag-spot {{ background: #831843; color: #fce7f3; border-color: #db2777; }}
    .tag-strep {{ background: #334155; color: #f1f5f9; border-color: #64748b; }}
    .tag-cmyc {{ background: #7f1d1d; color: #fee2e2; border-color: #dc2626; }}

    /* Candidate Table */
    table {{ width: 100%; border-collapse: collapse; margin-top: 15px; font-size: 14px; }}
    th, td {{ padding: 10px 14px; border: 1px solid #334155; text-align: left; }}
    th {{ background: #0f172a; color: #38bdf8; font-weight: 600; }}
    tr:nth-child(even) {{ background: #182234; }}
    .row-gold {{ background: #064e3b !important; color: #a7f3d0; font-weight: 600; }}
</style>
</head>
<body>
<div class="card">
    <h1>{gene} | PDB: {pdb_id} (Chain {chain_id}) &mdash; RSA &amp; 12-Mer Sliding Analysis</h1>
    
    <div>
        <span class="badge">Target Gene: {gene}</span>
        <span class="badge">PDB ID: {pdb_id}</span>
        <span class="badge">Crystal Chain: {chain_id}</span>
        <span class="badge">Resolved Length: {total_len} aa</span>
        <span class="badge">Mean Crystal RSA: {np.mean(rsa_list):.1f}%</span>
        <span class="badge badge-gold">&starf; Goldilocks 12-Mers: {goldilocks_count}</span>
        <span class="badge">Core RMSD vs AF2: {overall_rmsd:.2f} &Aring;</span>
    </div>

    <div class="metadata-box">
        <strong>📁 Input/Output File & Pathway Reference Tracking:</strong><br>
        &bull; <strong>Crystal Structure Input File:</strong> {os.path.abspath(cryst_path)}<br>
        &bull; <strong>AlphaFold2 Model File:</strong> {os.path.abspath(af2_path)}<br>
        &bull; <strong>Generated Analysis Report:</strong> {os.path.abspath(out_html)}
    </div>

    <div class="legend">
        <div class="legend-item"><span class="box line-coverage"></span> <strong>Green Line:</strong> Crystal Structure Sequence Coverage</div>
        <div class="legend-item"><span class="box line-buried"></span> <strong>Blue Line:</strong> Buried Residue (&lt;20% RSA)</div>
        <div class="legend-item"><span class="box line-exposed"></span> <strong>Orange Line:</strong> Exposed Residue (&ge;20% RSA)</div>
        <div class="legend-item"><span class="box" style="background: #facc15; color: #000;">Y</span> <strong>Yellow:</strong> Moderate AF2 Shift (2.5&ndash;4.0 &Aring;)</div>
        <div class="legend-item"><span class="box" style="background: #ef4444; color: #fff;">R</span> <strong>Red:</strong> Significant AF2 Shift (&gt; 4.0 &Aring;)</div>
    </div>

    <h2>Multi-Track Sequence, Coverage, Accessibility &amp; Tag-Swap View</h2>
    <div class="sequence-block">
"""
    for block_start in range(0, total_len, chunk_size):
        block_end = min(block_start + chunk_size, total_len)
        block_len = block_end - block_start
        
        # 1. Ruler Numbers
        ruler_nums = [' '] * block_len
        ruler_ticks = [' '] * block_len
        
        for j in range(block_len):
            idx = block_start + j
            p_num = res_nums[idx]
            if p_num % 10 == 0:
                ruler_ticks[j] = '|'
                num_str = str(p_num)
                st = j - len(num_str) + 1
                if st >= 0:
                    for k, ch in enumerate(num_str):
                        ruler_nums[st + k] = ch
            elif p_num % 5 == 0:
                ruler_ticks[j] = ':'
            else:
                ruler_ticks[j] = '.'
                
        num_spans = "".join([f"<span>{c}</span>" for c in ruler_nums])
        tick_spans = "".join([f"<span>{c}</span>" for c in ruler_ticks])
        
        html += f"<div class='track-row'><span class='track-label'>Ruler:</span><div class='track-content ruler-num'>{num_spans}</div></div>\n"
        html += f"<div class='track-row'><span class='track-label'></span><div class='track-content ruler-tick'>{tick_spans}</div></div>\n"
        
        # 2. Amino Acid Sequence
        seq_spans = ""
        for j in range(block_len):
            idx = block_start + j
            aa = cryst_seq[idx]
            p_num = res_nums[idx]
            shift = shifts_list[idx]
            rsa = rsa_list[idx]
            
            cls = ""
            if shift > 4.0: cls = "shift-high"
            elif shift > 2.5: cls = "shift-moderate"
            
            tip = f"Res {aa}{p_num} | RSA: {rsa:.1f}% | AF2 Shift: {shift:.2f} Å"
            seq_spans += f'<span class="{cls}" title="{tip}">{aa}</span>'
            
        html += f"<div class='track-row'><span class='track-label'>Amino Acid Sequence:</span><div class='track-content seq-row'>{seq_spans}</div></div>\n"
        
        # 3. Crystal Structure Coverage Line (Solid Green)
        cov_spans = "".join(["<span class='line-coverage'></span>" for _ in range(block_len)])
        html += f"<div class='track-row' style='margin-bottom:3px;'><span class='track-label'>Crystal Coverage:</span><div class='track-content'>{cov_spans}</div></div>\n"
        
        # 4. Buried vs Exposed Accessibility Line (Solid Blue vs Orange)
        acc_spans = ""
        for j in range(block_len):
            idx = block_start + j
            rsa = rsa_list[idx]
            cls = "line-buried" if rsa < 20.0 else "line-exposed"
            acc_spans += f"<span class='{cls}' title='Res {cryst_seq[idx]}{res_nums[idx]} RSA: {rsa:.1f}%'></span>"
        html += f"<div class='track-row' style='margin-bottom:6px;'><span class='track-label'>Buried (<20%) / Exposed:</span><div class='track-content'>{acc_spans}</div></div>\n"
        
        # 5. Primary Tag Option (12-AA Boxed Badge showing Hotspot Window)
        tag1_row = ""
        j = 0
        while j < block_len:
            idx = block_start + j
            matching_win = next((w for w in distinct_windows if w['idx'] == idx), None)
            if matching_win and (j + 12 <= block_len or idx + 12 <= total_len):
                w_span_len = min(12, block_len - j)
                px_width = w_span_len * 15
                t1_label = matching_win['tag1'][0]
                t1_cls = matching_win['tag1'][1]
                w_mean_rsa = matching_win['mean_rsa']
                tag1_row += f"<div class='tag-box {t1_cls}' style='width:{px_width}px;' title='Primary Option: {t1_label} | Window Mean RSA: {w_mean_rsa:.1f}%'>{t1_label}</div>"
                j += w_span_len
            else:
                tag1_row += "<span></span>"
                j += 1
        html += f"<div class='track-row' style='margin-bottom:3px;'><span class='track-label'>Primary Tag Option:</span><div class='track-content'>{tag1_row}</div></div>\n"
        
        # 6. Secondary Tag Option (12-AA Boxed Badge showing Hotspot Window)
        tag2_row = ""
        j = 0
        while j < block_len:
            idx = block_start + j
            matching_win = next((w for w in distinct_windows if w['idx'] == idx), None)
            if matching_win and (j + 12 <= block_len or idx + 12 <= total_len):
                w_span_len = min(12, block_len - j)
                px_width = w_span_len * 15
                t2_label = matching_win['tag2'][0]
                t2_cls = matching_win['tag2'][1]
                w_mean_rsa = matching_win['mean_rsa']
                tag2_row += f"<div class='tag-box {t2_cls}' style='width:{px_width}px;' title='Secondary Option: {t2_label} | Window Mean RSA: {w_mean_rsa:.1f}%'>{t2_label}</div>"
                j += w_span_len
            else:
                tag2_row += "<span></span>"
                j += 1
        html += f"<div class='track-row' style='margin-bottom:24px;'><span class='track-label'>Secondary Tag Option:</span><div class='track-content'>{tag2_row}</div></div>\n"
        
    html += """
    </div>

    <h2>12-Mer Sliding Window Cryptic Candidates &amp; Dual Tag-Swap Options</h2>
    <table>
        <tr>
            <th>Rank</th>
            <th>Residue Window</th>
            <th>12-Mer Sequence</th>
            <th>Mean RSA (%)</th>
            <th>Max AF2 Shift (&Aring;)</th>
            <th>Structure / Profile</th>
            <th>Primary Tag Option</th>
            <th>Secondary Tag Option</th>
        </tr>
"""
    sorted_windows = sorted(windows, key=lambda w: (w['is_goldilocks'], w['max_shift']), reverse=True)
    
    for rank, w in enumerate(sorted_windows[:30], 1):
        row_cls = "row-gold" if w['is_goldilocks'] else ""
        badge1 = f"<span class='tag-box {w['tag1'][1]}' style='padding:3px 8px;'>{w['tag1'][0]}</span>"
        badge2 = f"<span class='tag-box {w['tag2'][1]}' style='padding:3px 8px;'>{w['tag2'][0]}</span>"
        profile_desc = f"{w['struct_desc']} | {w['hydro']}"
        
        html += f"""<tr class="{row_cls}">
            <td>{rank}</td>
            <td>Res {w['start_res']} &ndash; {w['end_res']}</td>
            <td style="font-family:monospace; font-weight:700;">{w['seq']}</td>
            <td>{w['mean_rsa']:.1f}%</td>
            <td>{w['max_shift']:.2f} &Aring;</td>
            <td>{profile_desc}</td>
            <td>{badge1}</td>
            <td>{badge2}</td>
        </tr>"""
        
    html += """
    </table>
</div>
</body>
</html>
"""
    with open(out_html, "w") as f:
        f.write(html)

def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    input_dir = os.path.join(base_dir, "matching_pdbs_to_fastas")
    af2_dir = os.path.join(base_dir, "alphafold_structures")
    out_dir = os.path.join(base_dir, "rsa_12mer_reports")
    os.makedirs(out_dir, exist_ok=True)
    
    pdb_files = [f for f in os.listdir(input_dir) if f.endswith(".pdb")]
    
    print(f"[*] Found {len(pdb_files)} PDB files in {input_dir}")
    print(f"[*] Output directory: {out_dir}\n")
    
    master_candidates = []
    
    for f in pdb_files:
        pdb_path = os.path.join(input_dir, f)
        
        m = re.search(r"([A-Za-z0-9_-]+)_([0-9][a-zA-Z0-9]{3})\.pdb$", f)
        if m:
            gene = m.group(1)
            pdb_id = m.group(2).lower()
        else:
            m2 = re.search(r"([0-9][a-zA-Z0-9]{3})", f)
            if not m2:
                continue
            gene = "TARGET"
            pdb_id = m2.group(1).lower()
            
        print(f"==================================================")
        print(f"[*] Analyzing {gene} (PDB: {pdb_id.upper()})")
        
        cryst_data = compute_crystal_rsa_and_coords(pdb_path)
        if not cryst_data:
            print(f"[-] No valid peptide chains found for {f}")
            continue
            
        af2_filename = f"{gene}_AF2_{pdb_id}.pdb"
        af2_path = os.path.join(af2_dir, af2_filename)
        
        af2_seq, af2_ca = fast_parse_af2(af2_path)
        
        for c_id, c_dict in cryst_data.items():
            c_seq = c_dict['seq']
            c_rsa = c_dict['rsa']
            c_ca = c_dict['ca']
            c_ss = c_dict['ss']
            c_resnums = c_dict['res_nums']
            
            shifts, rmsd = local_align_and_shift(af2_seq, af2_ca, c_seq, c_ca)
            windows = compute_12mer_windows(c_seq, c_rsa, shifts, c_ss, c_resnums)
            
            report_name = f"{gene}_{pdb_id}_chain{c_id}_rsa_12mer.html"
            report_path = os.path.join(out_dir, report_name)
            
            generate_expanded_html_report(gene, pdb_id.upper(), c_id, c_seq, c_rsa, shifts, 
                                          c_resnums, windows, rmsd, pdb_path, af2_path, report_path)
            
            gold_hits = [w for w in windows if w['is_goldilocks']]
            print(f"[✓] Generated RSA Report: {report_name} | {len(gold_hits)} Goldilocks 12-mers found")
            
            for g_w in gold_hits:
                master_candidates.append({
                    'gene': gene,
                    'pdb': pdb_id.upper(),
                    'chain': c_id,
                    'window': f"Res {g_w['start_res']}-{g_w['end_res']}",
                    'seq': g_w['seq'],
                    'tag1': g_w['tag1'],
                    'tag2': g_w['tag2'],
                    'profile': f"{g_w['struct_desc']} | {g_w['hydro']}",
                    'shift': g_w['max_shift'],
                    'link': report_name
                })
                
    # Build Master Catalog
    catalog_html = os.path.join(out_dir, "master_12mer_candidates.html")
    with open(catalog_html, "w") as cat:
        cat.write("""<!DOCTYPE html><html><head><title>Master 12-Mer Cryptic Candidate Catalog</title>
        <style>body{font-family:sans-serif;margin:40px;background:#0f172a;color:#e2e8f0;}
        table{width:100%;border-collapse:collapse;margin-top:20px;}
        th,td{padding:12px;border:1px solid #334155;text-align:left;}
        th{background:#1e293b;color:#38bdf8;}
        tr:nth-child(even){background:#182234;}
        .gold-seq{color:#34d399;font-weight:700;font-family:monospace;}
        .tag-box{display:inline-block;padding:3px 8px;border-radius:4px;font-weight:700;font-size:11px;font-family:monospace;}
        .tag-alfa{background:#4c1d95;color:#e9d5ff;border:1px solid #7e22ce;}
        .tag-flag{background:#7c2d12;color:#ffedd5;border:1px solid #ea580c;}
        .tag-ha{background:#1e3a8a;color:#dbeafe;border:1px solid #3b82f6;}
        .tag-v5{background:#064e3b;color:#d1fae5;border:1px solid #10b981;}
        .tag-spot{background:#831843;color:#fce7f3;border:1px solid #db2777;}
        .tag-strep{background:#334155;color:#f1f5f9;border:1px solid #64748b;}
        .tag-cmyc{background:#7f1d1d;color:#fee2e2;border:1px solid #dc2626;}
        a{color:#38bdf8;text-decoration:none;font-weight:600;}a:hover{text-decoration:underline;}</style></head><body>
        <h1>Master 12-Mer Goldilocks Cryptic Epitope &amp; Dual Tag-Swap Catalog (15%–30% RSA)</h1>
        <table><tr><th>Gene</th><th>PDB ID</th><th>Residues</th><th>12-Mer Sequence</th><th>Structure Profile</th><th>Primary Tag Option</th><th>Secondary Tag Option</th><th>Report Link</th></tr>""")
        
        for c in sorted(master_candidates, key=lambda x: x['shift'], reverse=True):
            badge1 = f"<span class='tag-box {c['tag1'][1]}'>{c['tag1'][0]}</span>"
            badge2 = f"<span class='tag-box {c['tag2'][1]}'>{c['tag2'][0]}</span>"
            cat.write(f"<tr><td><strong>{c['gene']}</strong></td><td>{c['pdb']}</td><td>{c['window']}</td><td class='gold-seq'>{c['seq']}</td><td>{c['profile']}</td><td>{badge1}</td><td>{badge2}</td><td><a href='{c['link']}' target='_blank'>View Full Analysis</a></td></tr>")
            
        cat.write("</table></body></html>")
        
    print(f"\n[★] Master 12-Mer Cryptic Catalog created at: {catalog_html}")

if __name__ == "__main__":
    main()
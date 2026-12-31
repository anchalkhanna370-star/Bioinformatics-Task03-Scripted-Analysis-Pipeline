import argparse, csv, json, re, sys
from pathlib import Path
from collections import Counter
from datetime import datetime, timezone

ALPHABET = set("ACDEFGHIKLMNPQRSTVWY")
PARAMETERS = {"allowed_alphabet":"20 standard amino-acid symbols",
              "motifs":{"H-x(2)-H":"H..H","P-x(2)-P":"P..P"}}

def read_fasta(path):
    records=[]; header=None; seq=[]
    for n,line in enumerate(path.read_text(encoding="utf-8").splitlines(),1):
        line=line.strip()
        if not line or line.startswith(";"): continue
        if line.startswith(">"):
            if header is not None: records.append((header,"".join(seq)))
            header=line[1:].strip(); seq=[]
            if not header: raise ValueError(f"Empty FASTA header at line {n}")
        else:
            if header is None: raise ValueError(f"Sequence before FASTA header at line {n}")
            seq.append(re.sub(r"\\s+","",line).upper())
    if header is not None: records.append((header,"".join(seq)))
    if not records: raise ValueError("No FASTA records found")
    return records

def tsv(path, rows, fields):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t"); w.writeheader(); w.writerows(rows)

def main():
    ap=argparse.ArgumentParser(description="Run the HBB sequence analysis pipeline")
    ap.add_argument("--input",default="data/query_HBB_human.fasta")
    ap.add_argument("--outdir",default="results")
    a=ap.parse_args(); src=Path(a.input); out=Path(a.outdir); out.mkdir(parents=True,exist_ok=True)
    print("[1/4] Reading and validating FASTA")
    records=read_fasta(src); summaries=[]; comp=[]; motifs=[]
    print("[2/4] Calculating sequence statistics and composition")
    for header,s in records:
        if not s: raise ValueError(f"Empty sequence: {header}")
        bad=sorted(set(s)-ALPHABET)
        if bad: raise ValueError(f"Invalid residue symbols {bad}: {header}")
        c=Counter(s); length=len(s)
        summaries.append({"header":header,"length_aa":length,"distinct_residue_types":len(c),
                          "most_common_residue":c.most_common(1)[0][0],
                          "most_common_count":c.most_common(1)[0][1]})
        for aa in "ACDEFGHIKLMNPQRSTVWY":
            comp.append({"record":header,"amino_acid":aa,"count":c.get(aa,0),
                         "percentage":f"{100*c.get(aa,0)/length:.2f}"})
        for label,pat in PARAMETERS["motifs"].items():
            pos=[m.start()+1 for m in re.finditer(f"(?=({pat}))",s)]
            motifs.append({"record":header,"pattern":label,"count":len(pos),
                           "start_positions_1_based":",".join(map(str,pos)) or "None"})
    print("[3/4] Saving intermediate files")
    (out/"sequence_statistics.json").write_text(json.dumps(summaries,indent=2)+"\n",encoding="utf-8")
    tsv(out/"amino_acid_composition.tsv",comp,["record","amino_acid","count","percentage"])
    tsv(out/"motif_scan.tsv",motifs,["record","pattern","count","start_positions_1_based"])
    metadata={"pipeline":"HBB scripted sequence analysis","run_time_utc":datetime.now(timezone.utc).isoformat(),
              "input":str(src),"parameters":PARAMETERS,
              "steps":["FASTA validation","sequence statistics","amino-acid composition","simple motif scan"]}
    (out/"run_metadata.json").write_text(json.dumps(metadata,indent=2)+"\n",encoding="utf-8")
    print("[4/4] Writing final summary")
    lines=["# Pipeline run summary","",f"- Input: `{src}`",f"- Records: {len(records)}",
           "- Validation: passed for standard amino-acid symbols",""]
    for x in summaries:
        lines += [f"## {x['header']}",f"- Length: {x['length_aa']} amino acids",
                  f"- Distinct residue types: {x['distinct_residue_types']}",
                  f"- Most common residue: {x['most_common_residue']} ({x['most_common_count']})",""]
    lines += ["See `amino_acid_composition.tsv`, `motif_scan.tsv`, and JSON files for intermediate outputs.",
              "Motif matches are exploratory sequence patterns, not functional predictions."]
    (out/"pipeline_summary.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    print(f"Pipeline completed. Outputs saved in {out}.")
if __name__=="__main__":
    try: main()
    except Exception as e:
        print(f"ERROR: {e}",file=sys.stderr); raise SystemExit(1)

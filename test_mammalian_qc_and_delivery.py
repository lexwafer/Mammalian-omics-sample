import json, os, tempfile, subprocess, sys, csv

EXE = sys.executable + " mammalian_qc_and_delivery.py"

def write_tsv(rows, headers):
    fd, path = tempfile.mkstemp(suffix=".tsv")
    os.close(fd)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=headers, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    return path

def test_rna_qc():
    path = write_tsv(
        [{"Sample":"S1","RIN":"8.1","DV200":"70"},
         {"Sample":"S2","RIN":"6.5","DV200":"40"}],
        headers=["Sample","RIN","DV200"]
    )
    out = path + ".json"
    cmd = f"{EXE} rna-qc --input {path} --out {out}"
    subprocess.check_call(cmd, shell=True, cwd=os.path.dirname(__file__))
    data = json.load(open(out))
    assert data[0]["status"] == "PASS"
    assert data[1]["status"] == "FAIL"

def test_biodist_delta_ct():
    path = write_tsv(
        [{"Sample":"A","DeltaCt":"0","Efficiency":"2.0","CalVgPerDg":"1.0"},
         {"Sample":"B","DeltaCt":"1","Efficiency":"2.0","CalVgPerDg":"1.0"}],
        headers=["Sample","DeltaCt","Efficiency","CalVgPerDg"]
    )
    out = path + ".json"
    cmd = f"{EXE} biodist --input {path} --mode delta_ct --out {out}"
    subprocess.check_call(cmd, shell=True, cwd=os.path.dirname(__file__))
    data = json.load(open(out))
    a = next(d for d in data if d["sample"]=="A")["vg_per_dg"]
    b = next(d for d in data if d["sample"]=="B")["vg_per_dg"]
    assert abs(a-1.0) < 1e-6
    assert abs(b-0.5) < 1e-6  # ΔCt=1 -> 2^(-1)=0.5

def test_offtargets():
    path = write_tsv(
        [{"Sample":"S1","Locus":"site1","Reads":"100","OnTarget":"True","Predicted":"False"},
         {"Sample":"S1","Locus":"site2","Reads":"50","OnTarget":"False","Predicted":"True"}],
        headers=["Sample","Locus","Reads","OnTarget","Predicted"]
    )
    out = path + ".json"
    cmd = f"{EXE} offtargets --input {path} --out {out}"
    subprocess.check_call(cmd, shell=True, cwd=os.path.dirname(__file__))
    data = json.load(open(out))
    assert "S1" in data
    assert data["S1"]["off_target"] == 1
    assert data["S1"]["on_target"] == 1

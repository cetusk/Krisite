#!/usr/bin/env python3
"""原因究明用の記録基盤 2 本の限定検証（SPEC-phase5.md §5.10.14.149 / §5.10.14.150）。

本体へ接続する前に、ON 対照・OFF 非干渉・JSON 往復・式整合・末尾欠落負例を検証する。
各段で失敗が起きた時点で後続段を起動せず非零終了する（§150 C）。
"""
import json
import os
import subprocess
import sys

RES = []


def chk(name, got, want):
    ok = (got == want)
    RES.append(ok)
    print("  %-6s %-52s got=%r want=%r" % ("ok" if ok else "**NG**", name, got, want))
    return ok


def compile_one(src, out, defs):
    cmd = ["g++", "-std=c++20", "-O2", "-Wall", "-Wextra", "-Iinclude", "-Itests"]
    cmd += defs + [src, "-o", out]
    p = subprocess.run(cmd, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr, cmd


def validate_trace_file(path):
    """JSON Lines 記録を検証し (ok, reason, recs) を返す。"""
    if not os.path.exists(path):
        return False, "missing_file", []
    with open(path, encoding="utf-8") as f:
        raw = f.read().splitlines()
    recs = []
    for i, line in enumerate(raw):
        try:
            recs.append(json.loads(line))
        except Exception as e:
            return False, f"json_error_line_{i}:{e!r}", []
    if not recs:
        return False, "empty_file", recs
    if recs[0].get("rec") != "header":
        return False, "missing_header", recs
    if recs[-1].get("rec") != "dropped":
        return False, "incomplete_missing_dropped_trailer", recs
    # source 別式の整合検査（§150 A）
    for r in recs:
        if r.get("rec") != "region":
            continue
        for s in r.get("per_source", []):
            if not s.get("evaluated"):
                if s.get("path") != "未実施":
                    return False, "unevaluated_path_mismatch", recs
                continue
            path_kind = s.get("path")
            if path_kind == "forced":
                if s.get("w_front") != s.get("w_back") or s.get("forced_from") is None:
                    return False, "forced_formula_mismatch", recs
            elif path_kind == "winding_split":
                wf_exp = s.get("w_other") + s.get("c_front")
                wb_exp = s.get("w_other") + s.get("c_back")
                if s.get("w_front") != wf_exp or s.get("w_back") != wb_exp:
                    return False, "winding_split_formula_mismatch", recs
    return True, "ok", recs


def finish():
    ng = RES.count(False)
    print("判定の件数 %d / 通過 %d / 失敗 %d" % (len(RES), RES.count(True), ng))
    print("判定: %s" % ("限定検証は全件通過" if ng == 0 else "**失敗あり**"))
    return 0 if ng == 0 else 1


def main(outdir):
    os.makedirs(outdir, exist_ok=True)
    print("=== 原因究明用の記録基盤 2 本の限定検証 ===")

    # --- 段 1: 診断定義 ON ---
    print("--- 段 1: 診断定義 ON のコンパイルと実行 ---")
    exe_on = os.path.join(outdir, "test_cause_trace_on")
    rc, log, cmd = compile_one("tests/csg/test_cause_trace.cpp", exe_on, ["-DKRISITE_DIAG_CAUSE_TRACE=1"])
    with open(os.path.join(outdir, "compile_on.log"), "w") as f:
        f.write(" ".join(cmd) + "\n\n" + log)
    if not chk("段 1: ON のコンパイルが通る", rc, 0):
        print(log[-2000:])
        return finish()
    run_dir = os.path.join(outdir, "run_on")
    os.makedirs(run_dir, exist_ok=False)
    p = subprocess.run([exe_on, run_dir], capture_output=True, text=True)
    with open(os.path.join(outdir, "run_on.log"), "w") as f:
        f.write(p.stdout + p.stderr)
    for line in p.stdout.splitlines():
        print("    | " + line)
    if not chk("段 1: ON の実行が全件通過", p.returncode, 0):
        return finish()

    # --- 段 2: 診断定義 OFF（依存漏れの検査）---
    print("--- 段 2: 診断定義 OFF の単独 include ---")
    exe_off = os.path.join(outdir, "test_cause_trace_off")
    rc2, log2, cmd2 = compile_one("tests/csg/test_cause_trace_off.cpp", exe_off, [])
    with open(os.path.join(outdir, "compile_off.log"), "w") as f:
        f.write(" ".join(cmd2) + "\n\n" + log2)
    if not chk("段 2: OFF のコンパイルが通る", rc2, 0):
        print(log2[-2000:])
        return finish()
    p2 = subprocess.run([exe_off], capture_output=True, text=True)
    with open(os.path.join(outdir, "run_off.log"), "w") as f:
        f.write(p2.stdout + p2.stderr)
    for line in p2.stdout.splitlines():
        print("    | " + line)
    if not chk("段 2: OFF の実行が通過", p2.returncode, 0):
        return finish()
    with open(exe_off, "rb") as f:
        blob = f.read()
    if not chk("段 2: OFF のバイナリに記録の語が無い",
               (b"winding_split" in blob) or (b"vertex_split" in blob), False):
        return finish()

    # --- 段 3: JSON Lines の往復 + 式整合 + 負例検出 ---
    print("--- 段 3: JSON Lines の往復と負例検出 ---")
    jp = os.path.join(run_dir, "trace_ok.jsonl")
    ok_trace, reason_ok, recs = validate_trace_file(jp)
    if not chk("段 3: 正常記録ファイルが全検証通過", (ok_trace, reason_ok), (True, "ok")):
        return finish()
    chk("段 3: 落とした件数 0", [r for r in recs if r["rec"] == "dropped"][0]["count"], 0)

    rm = [r for r in recs if r["rec"] == "removed_face"]
    chk("段 3: 制御文字が可逆に往復する（タブ・CR）",
        rm[0]["where"] if rm else None, "loader.hpp:quantize\tcol\rreturn")
    chk("段 3: 量子化の同一索引を共線除去と区別",
        rm[0]["reason"] if rm else None, "量子化で同一索引")

    reg = [r for r in recs if r["rec"] == "region"]
    ps = reg[0]["per_source"] if reg else []
    chk("段 3: source 別の記録が 3 件", len(ps), 3)
    chk("段 3: forced と winding_split が混在",
        sorted({x["path"] for x in ps}), ["forced", "winding_split", "未実施"])
    chk("段 3: Ref 全体（op/stage/cell/local）が往復する",
        reg[0]["region"] if reg else None,
        {"op": 0, "stage": 5, "cell": {"depth": 3, "i": 1, "j": 2, "k": 3}, "local": 7})
    chk("段 3: representative Ref も往復する",
        reg[0]["representative"] if reg else None,
        {"op": 0, "stage": 3, "cell": {"depth": 3, "i": 1, "j": 2, "k": 3}, "local": 4})
    chk("段 3: 供給セルが Morton 切詰めでない鍵",
        ps[0]["forced_from"] if ps else None, {"depth": 3, "i": 1, "j": 2, "k": 2})
    chk("段 3: 未設定 forced_from は null",
        ps[1]["forced_from"] if len(ps) > 1 else "missing", None)
    chk("段 3: ルートセル (0,0,0,0) が有効な鍵として往復",
        reg[1]["cell"] if len(reg) > 1 else None, {"depth": 0, "i": 0, "j": 0, "k": 0})
    chk("段 3: 未実施の source が値 0 と区別される",
        [x["evaluated"] for x in ps], [True, True, False])

    vs = [r for r in recs if r["rec"] == "vertex_split"]
    cor = vs[0]["corners"] if vs else []
    chk("段 3: 隅が (元面, 局所隅) で特定できる",
        [(c["face"], c["local_corner"]) for c in cor], [(10, 0), (11, 2), (12, 1)])
    chk("段 3: 旧頂点 → 類 → 新頂点が辿れる",
        [(c["class"], c["new_vertex"]) for c in cor], [(0, 100), (0, 100), (1, 101)])

    ver = [r for r in recs if r["rec"] == "verify"]
    chk("段 3: 検算の前提の根拠が **未確認** のまま残る",
        ver[0]["premise_basis"] if ver else None, "**未確認**")
    chk("段 3: 有理数が文字列で残る",
        ver[0]["result"] if ver else None, "-69366264756244193/1")

    # 負例検証（§150 A・B）
    ok_bad, reason_bad, _ = validate_trace_file(os.path.join(run_dir, "trace_bad_formula.jsonl"))
    chk("段 3: 負例（式不整合）を不整合として拒否",
        (ok_bad, reason_bad), (False, "winding_split_formula_mismatch"))

    ok_tr, reason_tr, _ = validate_trace_file(os.path.join(run_dir, "trace_truncated.jsonl"))
    chk("段 3: 負例（末尾 dropped 欠落）を未完了として拒否",
        (ok_tr, reason_tr), (False, "incomplete_missing_dropped_trailer"))

    return finish()


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "."))

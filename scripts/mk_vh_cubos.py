import re, shutil
pares = [("trans_cplx", "trans_cplx_vh"), ("trans_au", "trans_au_vh"), ("trans_thiolH", "trans_thiolH_vh")]
for old, new in pares:
    s = open(old + ".inp").read()
    s = s.replace("PROJECT " + old + "\n", "PROJECT " + new + "\n")
    s = s.replace("SCF_GUESS ATOMIC", "SCF_GUESS RESTART")
    s = re.sub(r"\n[ \t]*WFN_RESTART_FILE_NAME[^\n]*", "", s)
    lines = s.split("\n")
    i = [k for k, l in enumerate(lines) if l.strip() == "&END PRINT"][-1]
    lines[i:i] = ["      &V_HARTREE_CUBE", "        STRIDE 2 2 2", "      &END V_HARTREE_CUBE"]
    open(new + ".inp", "w").write("\n".join(lines))
    shutil.copy(old + "-RESTART.wfn", new + "-RESTART.wfn")
    print("ok", new)

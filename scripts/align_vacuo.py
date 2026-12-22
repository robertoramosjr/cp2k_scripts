import sys, statistics, re
NUM = re.compile(r"-?\d+\.\d+[EeDd][+-]?\d+")
HA_EV = 27.211386
def le_cube(path):
    with open(path) as f:
        f.readline(); f.readline()
        na = int(f.readline().split()[0])
        dims = []
        for _ in range(3):
            parts = f.readline().split()
            dims.append(int(parts[0]))
        for _ in range(abs(na)):
            f.readline()
        nx, ny, nz = dims
        soma = [0.0] * nz
        idx = 0
        for linha in f:
            for tok in NUM.findall(linha):
                soma[idx % nz] += float(tok.replace("D", "E").replace("d", "e"))
                idx += 1
        assert idx == nx * ny * nz, "cubo incompleto"
    n_xy = nx * ny
    return [s / n_xy for s in soma]
def main(cube, saida_prefixo):
    prof = le_cube(cube)
    n = len(prof)
    borda = max(1, n // 10)
    ext = prof[:borda] + prof[-borda:]
    vac = statistics.mean(ext)
    dif = (statistics.mean(prof[:borda]) - statistics.mean(prof[-borda:])) * HA_EV
    with open(saida_prefixo + "_perfil.dat", "w") as f:
        for k, v in enumerate(prof):
            f.write("%d %.8f %.6f\n" % (k, v, (v - vac) * HA_EV))
    with open(saida_prefixo + "_vacuo.txt", "w") as f:
        f.write("cubo %s\nnz %d borda %d\nV_vacuo_Ha %.8f\nV_vacuo_eV %.6f\ndif_bordas_eV %.6f\n" % (cube, n, borda, vac, vac * HA_EV, dif))
    print("ALINHAMENTO_OK", saida_prefixo, "V_vac_eV=%.4f dif_bordas_eV=%.4f" % (vac * HA_EV, dif))
if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

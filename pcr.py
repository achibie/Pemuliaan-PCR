from Bio.Seq import Seq
from Bio.Restriction import AluI
from Bio.SeqUtils import gc_fraction

# Contoh sekuens gen target pemuliaan ternak
dna_target = Seq("ATGCGTACGTAGCTAGCTAGCTGATCGATCGATCGATCGTAGCTAGCTAGCATCGATCGTAGCTAGCTAG")

print(f"Panjang DNA Target : {len(dna_target)} bp")
print(f"Kadar GC           : {gc_fraction(dna_target) * 100:.2f}%\n")

# Simulasi Penempelan Primer
primer_f = "ATGCGTACGT"
primer_r = "GTAGCTAGCTAG"

pos_f = dna_target.find(primer_f)
pos_r = dna_target.find(primer_r)

if pos_f != -1 and pos_r != -1:
    produk_pcr = dna_target[pos_f : pos_r + len(primer_r)]
    print(f"[BERHASIL] Produk PCR teramplifikasi: {len(produk_pcr)} bp")
    
    # Simulasi Pemotongan Enzim Restriksi (RFLP)
    hasil_potong = AluI.catalyze(produk_pcr)
    print(f"Jumlah pita gel (enzim AluI): {len(hasil_potong)} pita")
    for i, fragmen in enumerate(hasil_potong, 1):
        print(f" -> Pita ke-{i} : {len(fragmen)} bp")
else:
    print("[GAGAL] Primer tidak cocok.")
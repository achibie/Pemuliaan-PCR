from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.Restriction import PstI, HinfI, AluI
from Bio.SeqUtils import gc_fraction

# 1. Identitas email untuk akses server resmi NCBI
Entrez.email = "mahasiswa.peternakan@contoh.ac.id"

# 2. Mengunduh sekuens gen IGF1 Ayam (FN675905) langsung dari server NCBI
kode_gen = "FN675905"
print(f"Menarik data gen IGF1 Ayam ({kode_gen}) dari server NCBI...")

handle = Entrez.efetch(db="nucleotide", id=kode_gen, rettype="fasta", retmode="text")
record = SeqIO.read(handle, "fasta")
handle.close()

# Ubah seluruh sekuens menjadi huruf kapital (.upper()) agar tidak gagal pencocokan
dna_igf1 = record.seq.upper()

print(f"\n[SUKSES] Data berhasil diunduh!")
print(f"Deskripsi : {record.description}")
print(f"Panjang   : {len(dna_igf1)} bp")
print(f"Kadar GC  : {gc_fraction(dna_igf1) * 100:.2f}%\n")

# 3. Simulasi PCR (Mengambil primer langsung dari posisi basa ke-161 sampai ke-800)
primer_f = str(dna_igf1[161:181])
primer_r_asli = str(dna_igf1[780:800].reverse_complement())

pos_f = dna_igf1.find(primer_f)
pos_r = dna_igf1.find(str(Seq(primer_r_asli).reverse_complement()))

if pos_f != -1 and pos_r != -1:
    produk_pcr = dna_igf1[pos_f : pos_r + len(primer_r_asli)]
    print(f"[HASIL AMPLIFIKASI PCR]")
    print(f"Primer Forward (5'->3') : {primer_f}")
    print(f"Primer Reverse (5'->3') : {primer_r_asli}")
    print(f"Ukuran Produk PCR       : {len(produk_pcr)} bp\n")
    
    # 4. Simulasi Pemotongan Enzim Restriksi (RFLP)
    print("--- Hasil Simulasi Pemotongan Enzim Restriksi (RFLP) ---")
    for enzim in [PstI, HinfI, AluI]:
        hasil_potong = enzim.catalyze(produk_pcr)
        ukuran_pita = [f"{len(f)} bp" for f in hasil_potong]
        print(f"Enzim {enzim.__name__:<6} -> Terbentuk {len(hasil_potong)} pita : {', '.join(ukuran_pita)}")
else:
    print("[GAGAL] Primer tidak cocok dengan sekuens.")
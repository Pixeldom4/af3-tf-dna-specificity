import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "jobs" / "batch1_crystal_complexes.json"

def rc(s): return s.translate(str.maketrans("ACGT","TGCA"))[::-1]
SEED=[20261129]
# CCD-code ligands, keyed by panel name. Separate from the ion list because the
# server takes them as entity type "CCD Code", not "Ion". See docs/methods_notes.md.
LIGANDS={"CAP_1CGP":[("CMP",2)]}
# from PDBe entity records; crystal construct, copy numbers per ONE complex
panel=[
 ("Gcn4_1YSA","MKDPAALKRARNTEAARRSRARKLQRMKQLEDKVEELLSKNYHLENEVARLKKLVGER",2,
   [("TTCCTATGACTCATCCAGTT",1),("AAACTGGATGAGTCATAGGA",1)],[]),
 ("Zif268_1AAY","MERPYACPVESCDRRFSRSDELTRHIRIHTGQKPFQCRICMRNFSRSDHLTTHIRTHTGEKPFACDICGRKFARSDERKRHTKIHLRQKD",1,
   [("AGCGTGGGCGT",1),("TACGCCCACGC",1)],[("ZN",3)]),
 ("Gal4_1D66","MKLLSSIEQACDICRLKKLKCSKEKPKCAKCLKNNWECRYSPKTKRSPLTRAHLTEVESRLERLEF",2,
   [("CCGGAGGACAGTCCTCCGG",1),("CCGGAGGACTGTCCTCCGG",1)],[("ZN",4)]),   # crystal has CD x4; native Zn used
 ("Pho4_1A0A","MKRESHKHAEQARRNRLAVALHELASLIPAEWKQQNVSAAPSKATTVEAACRYIRHLQQNGST",2,
   [("CTCACACGTGGGACTAG",1),("CTAGTCCCACGTGTGAG",1)],[]),
 ("Rap1_1IGN","GALPSHNKASFTDEEDEFILDVVRKNPTRRTTHTLYDEISHYVPNHTGNSIRHRFRVYLSKRLEYVYEVDKFGKLVRDDDGNLIKTKVLPPSIKRKFSADEDYTLAIAVKKQFYRDLFQIDPDTGRSLITDEDTPTAIARRNMTMDPNHVPGSEPNFAAYRTQSRRGPIAREFFKHFAEEHAAHTENAWRDRFRKFLLAYGIDDYISYYEAEKAQNREPEPMKNLTNRPKRPGVPTPGNYNSAAKR",1,
   [("CCGCACACCCACACACCAG",1),("CCTGGTGTGTGGGTGTGCG",1)],[]),          # ASU holds 2 complexes; one used
 ("Put3_1ZME","SVACLSCRKRHIKCPGGNPCQKCVTSNAICEYLEPSKKIVVSTKYLQQLQKDLNDKTEENNRLKALLLER",2,
   [("ACGGGAAGCCAACTCCG",1),("ACGGAGTTGGCTTCCCG",1)],[("ZN",4)]),     # 5-iodo-dU (5IU) converted to T
 ("LambdacI_1LMB","STKKKPLTQEQLEDARRLKAIYEKKKNELGLSQESVADKMGMGQSGVGALFNGINALNAYNAALLAKILKVSVEEFSPSIAREIYEMYEAVS",2,
   [("AATACCACTGGCGGTGATAT",1),("TATATCACCGCCAGTGGTAT",1)],[]),
 ("LexA_3JSO","MKALTARQQEVFDLIRDHISQTGMPPTRAEIAQRLGFRSPNAAEEHLKALARKGVIEIVSGASRGIRLLQEEEEGLPLVGRVAAGEPLLAQQHIEGHYQVDPSLFKPNADFLLRVSGMSMKDIGIMDGDLLAVHKTQDVRNGQVVVARIDDEVTVARLKKQGNKVELLPENSEFKPIVVDLRQQSFTIEGLAVGVIRNGDWL",2,
   [("TATACTGTATATATATACAGTA",2)],[]),                                  # one strand x2, pairs with 2-nt overhangs
 ("Fis_3IV5","MFEQRVNSDVLTVSTVNSQDQVTQKPLRDSVKQALKNYFAQLNGQDVNDLYELVLAEVEQPLLDMVMQYTRGNQTRAALMMGINRGTLRKKLKKYGMN",2,
   [("AAATTTGTTTGAATTTTGAGCAAATTT",1),("AAATTTGCTCAAAATTCAAACAAATTT",1)],[]),
 ("CAP_1CGP","VLGKPQTDPTLEWFLSHCHIHKYPSKSTLIHQGEKAETLYYIVKGSVAVLIKDEEGKEMILSYLNQGDFIGELGLFEEGQERSAWVRAKTACEVAEISYKKFRQLIQVNPDILMRLSAQMARRLQVTSEKVGNLAFLDVTGRIAQTLLNLAKQPDAMTHPDGMQIKITRQEIGQIVGCSRETVGRILKMLEDQNLISAHGKTIVV",2,
   [("GCGAAAAGTGTGACATATGTCACACTTTTCG",1),("CGAAAAGTGTGACATATGTCACACTTTTCGC",1)],[]),  # nicked crystal DNA rebuilt into a continuous duplex; cAMP as 2x CCD CMP
]
# --- duplex check: longest perfectly paired stretch between strands ---
def paired_len(a,b):
    r=rc(b); best=0
    for off in range(-len(r)+1,len(a)):
        run=0
        for i in range(len(a)):
            j=i-off
            if 0<=j<len(r) and a[i]==r[j]:
                run+=1; best=max(best,run)
            else: run=0
    return best
jobs=[]; report=[]
for name,prot,pc,dna,ions in panel:
    strands=[s for s,n in dna for _ in range(n)]
    assert all(set(s)<=set("ACGT") for s in strands), name
    assert len(strands)==2, f"{name}: need exactly 2 DNA strands for a duplex"
    pl=paired_len(strands[0],strands[1])
    report.append(f"{name:<15} prot {len(prot):>3}aa x{pc}  DNA {len(strands[0])}/{len(strands[1])} nt  paired {pl} bp  ions {ions or '-'}")
    assert pl>=10, f"{name}: strands do not form a duplex"
    seqs=[{"proteinChain":{"sequence":prot,"count":pc}}]
    seqs+= [{"dnaSequence":{"sequence":s,"count":n}} for s,n in dna]
    seqs+= [{"ion":{"ion":i,"count":n}} for i,n in ions]
    seqs+= [{"ligand":{"ligand":c,"count":n}} for c,n in LIGANDS.get(name,[])]
    jobs.append({"name":f"projE_B1_{name}","modelSeeds":SEED,"sequences":seqs,"dialect":"alphafoldserver","version":1})
OUT.parent.mkdir(parents=True,exist_ok=True)
json.dump(jobs,open(OUT,"w"),indent=2)
print("\n".join(report)); print(f"\n{len(jobs)} jobs written")

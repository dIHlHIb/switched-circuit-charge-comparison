"""Generate kernel-checkable integer additions. Do not filter failed comparisons."""
import json
from pathlib import Path
from collections import Counter
R=Path("results")
d=json.loads((R/"nor.duties").read_text())
assert len(d)==16
nor=[(a,x,b) for phase in d for kind,a,x,b in phase]
print("NOR",Counter(k for phase in d for k,*_ in phase))
d=json.loads((R/"fast.duties").read_text())
assert len(d)==16
fast=[(a,x,b) for phase in d for kind,a,x,b in phase]
print("fast",Counter(k for phase in d for k,*_ in phase))
good,bad=json.loads((R/"race.json").read_text())
assert len(good)==140 and len(bad)==1
race=[]
for l,r,g,a,b,limit,n,m,cut,y,gap,pre,post in good:
    race.extend([(limit,0,13930000000000),(10**16,pre,cut*10**6),(cut*m,post,y*m),
                 (y,1,480000000000),(0,0,gap)])
l,r,g,a,b,limit,n,m,cut,y,gap,pre,post=bad[0]
race.extend([(cut*10**6,-pre,10**16),(y*25000,-post,cut*25000),
             (480000000000,0,y),(2*m,0,49996),(0,0,gap)])
n,m,c,d,l,w,g=map(int,(R/"0.122875.counts").read_text().split())
hold=[(c,d+l,n*m),(n*m,-c,d+l),(w,0,0),(0,1,g)]
with open("Tables.lean","w") as f:
    def put(s):print(s,file=f)
    put("import Ledger\nnamespace Charge\nset_option maxRecDepth 4000\nset_option maxHeartbeats 4000000")
    refs=[]
    for name,items in [("gate",nor),("fast",fast),("race",race),("hold",hold)]:
        for k in range(0,len(items),80):
            row=name+str(k)
            refs.append(row)
            put("def "+row+" : List Bill := ["+",\n".join("⟨%d,%d,%d⟩"%x for x in items[k:k+80])+"]")
            put("theorem "+row+"_ok : Checks "+row+" = true := by decide +kernel")
    put("def chunks := ["+",".join(refs)+"]")
    put("theorem every : ∀ xs ∈ chunks, Checks xs = true := by")
    put("  intro xs hx\n  unfold chunks at hx")
    for r in refs:
        put("  rcases List.mem_cons.mp hx with h | hx\n  · rw [h]; exact "+r+"_ok")
    put("  exact False.elim (List.not_mem_nil hx)")
    put("theorem checked {ι : Type} {r : Row ι} {e : ℝ} (h : Exported chunks e r) : r.Pass e := discharge every h")
    put("""theorem applied {ι ρ : Type} [Finite ι] (F : ℕ → Flow ι ρ)
    (source : ∀ n k, Exported chunks (F n).e ((F n).table k))
    (init : ∀ i, (F 0).w i 0 ≤ 0)
    (reset : ∀ n, (∀ i, (F n).w i (F n).T ≤ 0) → ∀ j, (F (n+1)).w j 0 ≤ 0)
    (n : ℕ) {t : ℝ} (ht : t ∈ Set.Icc 0 (F n).T) (i : ι) :
    (F n).w i t ≤ 0 := viaTable every F source init reset n ht i
#print axioms applied""")
    put("#print axioms checked\nend Charge")
print("integer tests",len(nor),len(fast),len(race),len(hold))

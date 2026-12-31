import Barrier
import Mathlib.Tactic.NormNum

/- A bill a + d ≤ b expresses a step, a reset, or a strict integer
   separation (d=1). Units are those of the corresponding grid. -/
namespace Charge
structure Bill where
  a : ℤ
  d : ℤ
  b : ℤ

def Bill.ok (x : Bill) : Bool := decide (x.a + x.d ≤ x.b)
def Checks (xs : List Bill) := xs.all Bill.ok

theorem Bill.real {xs : List Bill} (cert : Checks xs = true)
    {x : Bill} (mem : x ∈ xs) : (x.a : ℝ) + (x.d : ℝ) ≤ (x.b : ℝ) := by
  have hx : x.ok = true := List.all_eq_true.mp cert x mem
  have h : x.a+x.d ≤ x.b := of_decide_eq_true hx
  exact_mod_cast h

variable {ι : Type}

/-- Unit-progress moving face. The real integrated flow is bounded by d.
    In particular the row depends on the exported arithmetic, even if
    the search for a and b was completely untrusted. -/
def Bill.flow (x : Bill) (i : ι) (top : ℝ) : Row ι :=
  ⟨top, (x.a : ℝ) + x.d - x.b, 0, i, 1, 0⟩

def Bill.below (x : Bill) (i : ι) : Row ι :=
  ⟨(x.a : ℝ) - x.b, 0, 0, i, 1, 0⟩

theorem Bill.flow_pass {xs : List Bill} (cert : Checks xs = true)
    {x : Bill} (mem : x ∈ xs) (i : ι) (e h : ℝ) :
    (x.flow i h).Pass e := by
  right; left
  simp only [flow,zero_mul,add_zero]
  exact ⟨le_rfl,sub_nonpos.mpr (Bill.real cert mem)⟩

theorem Bill.below_top {xs : List Bill} (cert : Checks xs = true)
    {x : Bill} (mem : x ∈ xs) (i : ι) (unit : x.d = 1) :
    (x.below i).top < 0 := by
  have h := Bill.real cert mem
  rw [unit,Int.cast_one] at h
  change (x.a : ℝ) - x.b < 0
  linarith

theorem Bill.switch {xs : List Bill} (cert : Checks xs = true)
    {x : Bill} (mem : x ∈ xs) {z z' A : ℝ}
    (old : z - x.a - A ≤ 0) (jump : z' - z ≤ x.d) : z' - x.b - A ≤ 0 := by
  linarith [Bill.real cert mem]

/-- Any phase assembled from the certified rows satisfies the arithmetic
    premise. The relation of a transistor box to a row stays explicit. -/
inductive Exported (chunks : List (List Bill)) (e : ℝ) : Row ι → Prop
  | flow (xs) (hx : xs ∈ chunks) (x : Bill) (hm : x ∈ xs) (i : ι) (h : ℝ) :
      Exported chunks e (x.flow i h)
  | below (xs) (hx : xs ∈ chunks) (x : Bill) (hm : x ∈ xs) (i : ι) (unit : x.d = 1) :
      Exported chunks e (x.below i)

  | damped (xs) (hx : xs ∈ chunks) (x : Bill) (hm : x ∈ xs) (r : Row ι)
      (nonneg : 0 ≤ r.decay)
      (bound : r.debit + r.decay * r.top ≤ (x.a : ℝ) + x.d - x.b) :
      Exported chunks e r
  | linked (xs) (hx : xs ∈ chunks) (x : Bill) (hm : x ∈ xs) (r : Row ι)
      (nonneg : 0 ≤ r.c) (unit : x.d = 1)
      (bound : e + (x.b : ℝ) - x.a ≤ r.miss) :
      Exported chunks e r

theorem discharge {chunks : List (List Bill)} (checks : ∀ xs ∈ chunks, Checks xs = true)
    {r : Row ι} {e : ℝ} (h : Exported chunks e r) : r.Pass e := by
  cases h with
  | flow xs hx x hm i z => exact Bill.flow_pass (checks xs hx) hm i e z
  | below xs hx x hm i unit => exact Or.inl (Bill.below_top (checks xs hx) hm i unit)

  | damped xs hx x hm r hn hb =>
    exact Or.inr (Or.inl ⟨hn,hb.trans (sub_nonpos.mpr (Bill.real (checks xs hx) hm))⟩)
  | linked xs hx x hm r hn hu hb =>
    have hh := Bill.real (checks xs hx) hm
    rw [hu,Int.cast_one] at hh
    exact Or.inr (Or.inr ⟨hn,by linarith⟩)

/-- Discharge the drift / exclusion arithmetic from a checked file.
    Flow has no sign or Pass assumption. It supplies balances and coverage. -/
theorem viaTable {chunks : List (List Bill)}
    (checks : ∀ xs ∈ chunks, Checks xs = true)
    [Finite ι] {ρ : Type} (F : ℕ → Flow ι ρ)
    (source : ∀ n k, Exported chunks (F n).e ((F n).table k))
    (init : ∀ i, (F 0).w i 0 ≤ 0)
    (reset : ∀ n, (∀ i, (F n).w i (F n).T ≤ 0) → ∀ j, (F (n+1)).w j 0 ≤ 0)
    (n : ℕ) {t : ℝ} (ht : t ∈ Set.Icc 0 (F n).T) (i : ι) :
    (F n).w i t ≤ 0 := by
  let P : ℕ → Phase ι ρ := fun j =>
    ⟨F j, fun k => discharge checks (source j k)⟩
  exact hybrid P init reset n ht i

#print axioms discharge
#print axioms Bill.switch
end Charge

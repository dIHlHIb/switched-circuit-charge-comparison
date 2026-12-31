import Ledger
/- What the integer tables do NOT do. `Exported` does not tie a trace row to a particular checked
   line, so the single line 0+0 ≤ 0 already serves every row that passes by drift. The tables are
   an arithmetic re-check of the program's sums. They add no strength to `applied`. -/
namespace Charge
variable {ι : Type}
def one : List Bill := [⟨0,0,0⟩]
/-- One trivial line 0+0 ≤ 0 exports EVERY row that passes by drift. -/
theorem drift_free (r : Row ι) (e : ℝ) (h : 0 ≤ r.decay) (k : r.debit + r.decay*r.top ≤ 0) :
    Exported [one] e r :=
  Exported.damped one (by simp) ⟨0,0,0⟩ (by simp [one]) r h (by simpa using k)
/-- and `viaTable` with that one-line table gives the whole conclusion for any drift-passing flow. -/
theorem empty_table_suffices [Finite ι] {ρ : Type} (F : ℕ → Flow ι ρ)
    (p : ∀ n k, 0 ≤ ((F n).table k).decay ∧ ((F n).table k).debit + ((F n).table k).decay*((F n).table k).top ≤ 0)
    (init : ∀ i, (F 0).w i 0 ≤ 0)
    (reset : ∀ n, (∀ i, (F n).w i (F n).T ≤ 0) → ∀ j, (F (n+1)).w j 0 ≤ 0)
    (n : ℕ) {t : ℝ} (ht : t ∈ Set.Icc 0 (F n).T) (i : ι) : (F n).w i t ≤ 0 :=
  viaTable (chunks := [one]) (by intro xs h; simp at h; subst h; rfl) F
    (fun n k => drift_free _ _ (p n k).1 (p n k).2) init reset n ht i
#print axioms empty_table_suffices
end Charge

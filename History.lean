import Barrier
import Mathlib.Tactic.Ring
open Set
namespace Charge
/- U is cumulative absolute injected charge. Use a rate R at least B/W.
   The window hypothesis is stated on all subwindows by nonnegativity. -/
structure Budget where
  U : ℝ → ℝ
  cont : Continuous U
  mono : Monotone U
  B : ℝ
  W : ℝ
  R : ℝ
  period : 0 < W
  nonneg : 0 ≤ R
  pays : B ≤ R*W
  window : ∀ s t, 0 ≤ s → s ≤ t → t-s ≤ W → U t - U s ≤ B

namespace Budget
variable (D : Budget)

theorem suffix {s t : ℝ} (hs : 0 ≤ s) (h : s ≤ t) :
    D.U t - D.U s ≤ D.B + D.R*(t-s) := by
  obtain ⟨n,hn⟩ := exists_nat_gt ((t-s)/D.W)
  have htime := (div_lt_iff₀ D.period).mp hn
  clear hn
  induction n generalizing t with
  | zero => simp only [Nat.cast_zero, zero_mul] at htime; linarith
  | succ n ih =>
    by_cases short : t-s ≤ D.W
    · exact (D.window s t hs h short).trans
        (le_add_of_nonneg_right (mul_nonneg D.nonneg (sub_nonneg.mpr h)))
    push_cast at htime
    have first := ih (t:=t-D.W) (by linarith) (by linarith)
    have last := D.window (t-D.W) t (by linarith) (by linarith [D.period]) (by linarith)
    linarith [D.pays]

def net (t : ℝ) := D.U t - D.R*t

theorem least (t : ℝ) (ht : 0 ≤ t) :
    ∃ s ∈ Icc 0 t, ∀ u ∈ Icc 0 t, D.net s ≤ D.net u := by
  have hc : Continuous D.net := D.cont.sub (continuous_const.mul continuous_id)
  obtain ⟨s,hs,h⟩ := isCompact_Icc.exists_isMinOn (nonempty_Icc.mpr ht) hc.continuousOn
  exact ⟨s,hs,fun _ hu => h hu⟩

noncomputable def stamp (t : ℝ) : ℝ := if ht : 0 ≤ t then
  Classical.choose (D.least t ht) else 0

theorem stamp_spec {t : ℝ} (ht : 0 ≤ t) :
    D.stamp t ∈ Icc 0 t ∧ ∀ u ∈ Icc 0 t, D.net (D.stamp t) ≤ D.net u := by
  simp only [stamp, dif_pos ht]
  exact Classical.choose_spec (D.least t ht)

noncomputable def A (t : ℝ) := D.net t - D.net (D.stamp t)

theorem cap {t : ℝ} (ht : 0 ≤ t) : 0 ≤ D.A t ∧ D.A t ≤ D.B := by
  obtain ⟨h,k⟩ := D.stamp_spec ht
  refine ⟨sub_nonneg.mpr (k t ⟨ht,le_rfl⟩), ?_⟩
  unfold A net
  linarith [D.suffix h.1 h.2]

theorem increments {s t : ℝ} (hs : 0 ≤ s) (h : s ≤ t) :
    D.U t-D.U s-D.R*(t-s) ≤ D.A t-D.A s ∧ D.A t-D.A s ≤ D.U t-D.U s := by
  obtain ⟨ms,ls⟩ := D.stamp_spec hs
  obtain ⟨mt,lt⟩ := D.stamp_spec (hs.trans h)
  constructor
  · have q := lt (D.stamp s) ⟨ms.1,ms.2.trans h⟩
    unfold A net
    unfold net at q
    linarith
  · rcases le_total (D.stamp t) s with h' | h'
    · have q := ls (D.stamp t) ⟨mt.1,h'⟩
      unfold A net
      unfold net at q
      linarith [mul_le_mul_of_nonneg_left h D.nonneg]
    · have q := (D.cap hs).1
      unfold A net at *
      linarith [D.mono h',mul_le_mul_of_nonneg_left mt.2 D.nonneg]

theorem variation {s t : ℝ} (hs : 0 ≤ s) (ht : 0 ≤ t) :
    |D.A t - D.A s| ≤ |D.U t - D.U s| + D.R * |t - s| := by
  have aux : ∀ x y, 0 ≤ x → x ≤ y →
      |D.A y - D.A x| ≤ |D.U y - D.U x| + D.R * |y - x| := by
    intro x y hx hxy
    obtain ⟨h₁,h₂⟩ := D.increments hx hxy
    have h₃ := sub_nonneg.mpr (D.mono hxy)
    have h₄ := sub_nonneg.mpr hxy
    rw [abs_of_nonneg h₃, abs_of_nonneg h₄]
    exact abs_le.mpr ⟨by linarith, by linarith [mul_nonneg D.nonneg h₄]⟩
  rcases le_total s t with h | h
  · exact aux s t hs h
  · rw [abs_sub_comm (D.A t), abs_sub_comm (D.U t), abs_sub_comm t]
    exact aux t s ht h

theorem memoryContinuous : ContinuousOn D.A (Ici 0) := by
  intro s hs
  have hc : Continuous (fun t => |D.U t - D.U s| + D.R * |t - s|) :=
    (D.cont.sub continuous_const).abs.add
      (continuous_const.mul (continuous_id.sub continuous_const).abs)
  rw [Metric.continuousWithinAt_iff]
  intro ε he
  obtain ⟨δ,hd,h⟩ := Metric.continuousAt_iff.mp (hc.continuousAt (x := s)) ε he
  refine ⟨δ,hd,?_⟩
  intro t ht hts
  have h' := h hts
  simp only [Real.dist_eq, sub_self, abs_zero, mul_zero, add_zero, sub_zero] at h'
  rw [Real.dist_eq]
  exact (D.variation hs ht).trans_lt ((le_abs_self _).trans_lt h')

#print axioms memoryContinuous


theorem origin : D.A 0 = 0 := by
  have h := (D.stamp_spec (t:=0) le_rfl).1
  have hz : D.stamp 0 = 0 := le_antisymm h.2 h.1
  simp [A,hz]

/-- Cancellation for a signed projection, already summed over its inputs. -/
theorem cancel {s t z₁ z₂ f a b : ℝ} (hs : 0 ≤ s) (h : s ≤ t)
    (flow : z₂-z₁ ≤ f + (D.U t-D.U s)) :
    (z₂-b-D.A t)-(z₁-a-D.A s) ≤ f+D.R*(t-s)-(b-a) := by
  linarith [(D.increments hs h).1]

end Budget

/-- Scalar recurrence used after peeling one full window of an exponential
    memory. The bound is certified by a supersolution, no infinite sum. -/
theorem decayBound {a : ℕ → ℝ} {b m q : ℝ} (init : a 0 ≤ m)
    (pos : 0 ≤ q) (cost : b + q*m ≤ m)
    (next : ∀ n, a (n+1) ≤ b + q*a n) (n : ℕ) : a n ≤ m := by
  induction n with
  | zero => exact init
  | succ k ih => exact (next k).trans ((add_le_add_left
      (mul_le_mul_of_nonneg_left ih pos) b).trans cost)

#print axioms Budget.cancel
#print axioms Budget.cap
#print axioms decayBound
end Charge

import Compression

open JointGain

example {K : Type} (n : Nat) (L U : Nat → K → Int) (P : Nat → Int) :
    (∃ s : Nat → K → Int,
      (∀ i, i < n → ∀ k, L i k ≤ s i k) ∧
      (∀ i, i < n → ∀ k, s i k + (P (i+1) - P i) ≤ U i k) ∧
      (∀ i, i+1 < n → ∀ k, s i k + (P (i+1) - P i) ≤ s (i+1) k)) ↔
    ∀ i j, i ≤ j → j < n → ∀ k, P (j+1) - P i ≤ U j k - L i k :=
  placement n L U P

example {K : Type} (n q : Nat) (L U : Nat → K → Int) (P w : Nat → Int) (M : Int)
    (hq : 0 < q) (h0 : P 0 = 0)
    (hm : ∀ i j, i ≤ j → j ≤ n → P i ≤ P j)
    (hcap : P n ≤ M * (q : Int))
    (hfit : ∀ i j, i ≤ j → j < n → ∀ k, P (j+1) - P i ≤ (U j k - L i k) * (q : Int)) :
    ∃ R : Nat → Int, R 0 = 0 ∧ R n ≤ M ∧
      (∀ i j, i ≤ j → j ≤ n → R i ≤ R j) ∧
      (∃ s : Nat → K → Int,
         (∀ i, i < n → ∀ k, L i k ≤ s i k) ∧
         (∀ i, i < n → ∀ k, s i k + (R (i+1) - R i) ≤ U i k) ∧
         (∀ i, i+1 < n → ∀ k, s i k + (R (i+1) - R i) ≤ s (i+1) k)) ∧
      reward w P n ≤ (q : Int) * reward w R n :=
  integerChain n q L U P w M hq h0 hm hcap hfit

#check @JointGain.placement
#check @JointGain.integerChain
#print JointGain.reward
#print axioms JointGain.placement
#print axioms JointGain.integerChain

example (P w : Nat → Int) : reward w P 0 = 0 := by simp [reward]
example (P w : Nat → Int) (n : Nat) :
    reward w P (n+1) = reward w P n + w n * (P (n+1) - P n) := by
  simp [reward]

example {K : Type} (A B : (K → Int) → Int) (z : Nat → K → Int) (L q N : Nat)
    (m r : Int) (hq : 0 < q) (hr : r ≤ m)
    (ha : ∀ x, A x ≤ m) (hb : ∀ y, B y ≤ m)
    (hA : ∀ x y : K → Int, (∀ k, x k ≤ y k) → A y ≤ A x)
    (hz : ∀ i j : Nat, i ≤ j → ∀ k, z i k + j ≤ z j k + i)
    (hL : L ≤ (N+1)*q) :
    ∃ s < q, total (fun t ↦ if t < L then A (z t) + B (z t) - m - r else 0) L ≤
      (q : Int) * total (fun j ↦ max 0 (A (fun k ↦ z (s+j*q) k + q) +
        B (z (s+j*q)) - m - r)) N + (q : Int) * (m-r) ∧
      (∀ i j, i < j → j < N → ∀ k, z (s+i*q) k + q ≤ z (s+j*q) k) :=
  gridUpper A B z L q N m r hq hr ha hb hA hz hL

example (h : Int) (hh : 0 < h) (ds : List Int) :
    power h ds ≤ (ds.length : Int) * (h*h) ∧
    (power h ds = (ds.length : Int) * (h*h) ↔ ∀ d ∈ ds, d = h) :=
  prescription h hh ds

example (d h : Int) (ds : List Int) :
    power h (d::ds) = d * max 0 (2*h-d) + power h ds := by simp [power]

#check @JointGain.gridUpper
#check @JointGain.prescription
#print axioms JointGain.gridUpper
#print axioms JointGain.prescription

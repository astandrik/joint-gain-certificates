import Init

/-!
An integer certificate for diagonal segments in any number of coordinates.
For row i the prescribed displacement is P (i+1) - P i in every coordinate.
Only indices below n are used. Durations equal to zero are permitted.
-/
namespace JointGain

variable {K : Type}

def Placed (n : Nat) (L U : Nat → K → Int) (P : Nat → Int)
    (start : Nat → K → Int) : Prop :=
  (∀ i, i < n → ∀ k, L i k ≤ start i k) ∧
  (∀ i, i < n → ∀ k, start i k + (P (i+1) - P i) ≤ U i k) ∧
  (∀ i, i+1 < n → ∀ k, start i k + (P (i+1) - P i) ≤ start (i+1) k)

def Fits (n : Nat) (L U : Nat → K → Int) (P : Nat → Int) : Prop :=
  ∀ i j, i ≤ j → j < n → ∀ k, P (j+1) - P i ≤ U j k - L i k

def earliest (L : Nat → K → Int) (P : Nat → Int) : Nat → K → Int
  | 0 => L 0
  | i+1 => fun k ↦ max (L (i+1) k) (earliest L P i k + (P (i+1) - P i))

theorem attained (L : Nat → K → Int) (P : Nat → Int) (j : Nat) (k : K) :
    ∃ i ≤ j, earliest L P j k = L i k + (P j - P i) := by
  induction j with
  | zero => exact ⟨0, by omega, by simp [earliest]⟩
  | succ j ih =>
    obtain ⟨i, hi, hv⟩ := ih
    simp only [earliest]
    by_cases h : L (j+1) k ≥ earliest L P j k + (P (j+1) - P j)
    · exact ⟨j+1, by omega, by omega⟩
    · exact ⟨i, by omega, by omega⟩

theorem placement (n : Nat) (L U : Nat → K → Int) (P : Nat → Int) :
    (∃ start, Placed n L U P start) ↔ Fits n L U P := by
  constructor
  · rintro ⟨s, hL, hU, hstep⟩ i j hij hj k
    have hb := hL i (by omega) k
    have aux : ∀ t, i ≤ t → t < n → s i k + P t - P i ≤ s t k := by
      intro t
      induction t with
      | zero =>
        intro ht _
        have hi : i = 0 := by omega
        subst i
        omega
      | succ t ih =>
        intro ht ht'
        by_cases h : i = t+1
        · subst i
          omega
        have hprev := ih (by omega) (by omega)
        have := hstep t ht' k
        omega
    have hs := aux j hij hj
    have hd := hU j hj k
    omega
  · intro h
    refine ⟨earliest L P, ?_, ?_, ?_⟩
    · intro i _ k
      cases i with
      | zero => exact Int.le_refl _
      | succ i => simp only [earliest]; omega
    · intro j hj k
      obtain ⟨i, hi, he⟩ := attained L P j k
      have := h i j hi hj k
      omega
    · intro i _ k
      simp only [earliest]
      omega

def rounded (P : Nat → Int) (q : Nat) (s i : Nat) : Int := (P i + s) / q

theorem commonFloor {q : Nat} (hq : 0 < q) (s : Nat) (p r u : Int)
    (h : p - r ≤ u * (q : Int)) :
    (p+s) / (q : Int) - (r+s) / (q : Int) ≤ u := by
  have pos : 0 < (q : Int) := by omega
  have h' : p+s ≤ r+s+u*(q : Int) := by omega
  have d := Int.ediv_le_ediv pos h'
  rw [Int.add_mul_ediv_right _ _ (by omega)] at d
  omega

def total (f : Nat → Int) : Nat → Int
  | 0 => 0
  | i+1 => total f i + f i

theorem totalShift (f : Nat → Int) (q : Nat) :
    total (fun j ↦ f (j+1)) q + f 0 = total f q + f q := by
  induction q with
  | zero => simp [total]
  | succ q ih =>
    simp only [total]
    omega

theorem meanPrefix (q : Nat) (hq : 0 < q) (p : Int) (hp : 0 ≤ p) :
    total (fun s ↦ (p+s) / (q : Int)) q = p := by
  suffices ∀ r : Nat, total (fun s ↦ ((r : Int)+s) / (q : Int)) q = r by
    simpa [Int.toNat_of_nonneg hp] using this p.toNat
  intro r
  induction r with
  | zero =>
    have h : ∀ t, t ≤ q → total (fun s ↦ ((0 : Int)+s) / (q : Int)) t = 0 := by
      intro t
      induction t with
      | zero => simp [total]
      | succ t ih =>
        intro ht
        rw [total, ih (by omega), Int.ediv_eq_zero_of_lt (by omega) (by omega)]
        rfl
    exact h q (by omega)
  | succ r ih =>
    let f := fun s : Nat ↦ ((r : Int)+s) / (q : Int)
    have h := totalShift f q
    have h1 : f q = f 0 + 1 := by
      simp only [f, Int.natCast_zero, Int.add_zero]
      exact Int.add_ediv_of_dvd_right (Int.dvd_refl _) |>.trans (by
        rw [Int.ediv_self (by omega)])
    have h2 : total f q = r := ih
    have heq : (fun s : Nat ↦ (((r+1 : Nat) : Int)+s) / (q : Int)) =
        (fun j ↦ f (j+1)) := by
      funext i
      simp only [f]
      congr 1
      omega
    rw [heq]
    omega

def reward (w P : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => reward w P n + w n * (P (n+1) - P n)

theorem totalLinear (n : Nat) (a : Int) (f g h : Nat → Int) :
    total (fun i ↦ f i + a * (g i - h i)) n =
    total f n + a * (total g n - total h n) := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    simp only [total, ih]
    simp only [Int.mul_sub, Int.mul_add]
    omega

theorem meanReward (q n : Nat) (hq : 0 < q) (w P : Nat → Int)
    (hp : ∀ i, i ≤ n → 0 ≤ P i) :
    total (fun s ↦ reward w (rounded P q s) n) q = reward w P n := by
  induction n with
  | zero =>
    simp only [reward]
    clear hq
    induction q with
    | zero => rfl
    | succ q ih => simp [total, ih]
  | succ n ih =>
    have hh := ih (fun i hi ↦ hp i (by omega))
    simp only [reward]
    rw [totalLinear, hh]
    simp only [rounded]
    rw [meanPrefix q hq (P (n+1)) (hp _ (by omega)),
        meanPrefix q hq (P n) (hp _ (by omega))]

theorem maxGeMean (q : Nat) (hq : 0 < q) (f : Nat → Int) :
    ∃ i < q, total f q ≤ (q : Int) * f i := by
  suffices ∀ n, 0 < n → ∃ i < n, ∀ j < n, f j ≤ f i by
    obtain ⟨i, hi, hm⟩ := this q hq
    have h : ∀ n, n ≤ q → total f n ≤ (n : Int) * f i := by
      intro n
      induction n with
      | zero => simp [total]
      | succ n ih =>
        intro hn
        have hp := ih (by omega)
        have hu := hm n (by omega)
        simp only [total, Int.natCast_succ, Int.add_mul, Int.one_mul]
        omega
    exact ⟨i, hi, h q (by omega)⟩
  intro n
  induction n with
  | zero => omega
  | succ n ih =>
    intro _
    by_cases hn : n = 0
    · subst n
      exact ⟨0, by omega, fun j h ↦ by have : j = 0 := by omega
                                       subst j
                                       exact Int.le_refl _⟩
    obtain ⟨i, hi, he⟩ := ih (by omega)
    by_cases h : f n ≤ f i
    · refine ⟨i, by omega, ?_⟩
      intro j hj
      by_cases h' : j = n
      · simpa [h'] using h
      exact he j (by omega)
    · refine ⟨n, by omega, ?_⟩
      intro j hj
      by_cases h' : j = n
      · simp [h']
      have := he j (by omega)
      omega

/-- Common-denominator prefix times satisfying the window constraints yield
an integer placement with at least the original weighted duration. -/
theorem integerChain (n q : Nat) (L U : Nat → K → Int) (P w : Nat → Int) (M : Int)
    (hq : 0 < q) (h0 : P 0 = 0)
    (hm : ∀ i j, i ≤ j → j ≤ n → P i ≤ P j)
    (hcap : P n ≤ M * (q : Int))
    (hfit : ∀ i j, i ≤ j → j < n → ∀ k, P (j+1) - P i ≤ (U j k - L i k) * (q : Int)) :
    ∃ R : Nat → Int, R 0 = 0 ∧ R n ≤ M ∧
      (∀ i j, i ≤ j → j ≤ n → R i ≤ R j) ∧
      (∃ start, Placed n L U R start) ∧ reward w P n ≤ (q : Int) * reward w R n := by
  obtain ⟨s, hs, hv⟩ := maxGeMean q hq (fun s ↦ reward w (rounded P q s) n)
  have hpos : ∀ i, i ≤ n → 0 ≤ P i := by
    intro i hi
    have := hm 0 i (by omega) hi
    omega
  rw [meanReward q n hq w P hpos] at hv
  have hz : rounded P q s 0 = 0 := by
    unfold rounded
    exact Int.ediv_eq_zero_of_lt (by omega) (by omega)
  refine ⟨rounded P q s, hz, ?_, ?_, ?_, hv⟩
  · have ht := commonFloor hq s (P n) (P 0) M (by omega)
    unfold rounded at hz ⊢
    omega
  · intro i j hij hj
    exact Int.ediv_le_ediv (by omega) (Int.add_le_add_right (hm i j hij hj) _)
  · apply (placement n L U (rounded P q s)).mpr
    intro i j hij hj k
    exact commonFloor hq s (P (j+1)) (P i) (U j k - L i k) (hfit i j hij hj k)

end JointGain

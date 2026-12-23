import Segments

/-!
Finite, scaled version of the shifted-grid bound. q is the number of
ticks in a selected segment. The total budget is (N+1)*q. A and B can be
upper and lower orthant counts in common mass units m. A is antitone.
-/
namespace JointGain

variable {K : Type}

def Faster (z : Nat → K → Int) : Prop :=
  ∀ a b, a ≤ b → ∀ k, z a k + b ≤ z b k + a

def AntitoneCounts (A : (K → Int) → Int) : Prop :=
  ∀ x y, (∀ k, x k ≤ y k) → A y ≤ A x

def along (f : Nat → Int) (q s i : Nat) := f (s + i*q)

def leftMass (A : (K → Int) → Int) (z : Nat → K → Int) (L : Nat) (r : Int)
    (t : Nat) : Int := if t < L then A (z t) else r

def rightMass (B : (K → Int) → Int) (z : Nat → K → Int) (L : Nat) (m : Int)
    (t : Nat) : Int := if t < L then B (z t) else m

def block (A B : (K → Int) → Int) (z : Nat → K → Int) (q : Nat) (m r : Int)
    (t : Nat) := max 0 (A (fun k ↦ z t k + q) + B (z t) - m - r)

def fine (A B : (K → Int) → Int) (z : Nat → K → Int) (L : Nat) (m r : Int)
    (t : Nat) := if t < L then A (z t) + B (z t) - m - r else 0

theorem sumLe (u v : Nat → Int) (n : Nat) (h : ∀ i, i < n → u i ≤ v i) :
    total u n ≤ total v n := by
  induction n with
  | zero => simp only [total]; omega
  | succ n ih =>
    have hp := ih (fun i hi ↦ h i (by omega))
    have hn := h n (by omega)
    simp only [total]
    omega

theorem addUniform (u : Nat → Int) (n : Nat) (c : Int) :
    total (fun i ↦ u i + c) n = total u n + (n : Int) * c := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    simp only [total, ih, Int.natCast_succ, Int.add_mul, Int.one_mul]
    omega

theorem tile (f : Nat → Int) (q n : Nat) :
    total f (n*q) = total (fun s ↦ total (along f q s) n) q := by
  have append (a k : Nat) :
      total f (a+k) = total f a + total (fun j ↦ f (a+j)) k := by
    induction k with
    | zero => simp [total]
    | succ k ih =>
      change total f (a+k) + f (a+k) =
        total f a + (total (fun j ↦ f (a+j)) k + f (a+k))
      omega
  have plus (g h : Nat → Int) (a : Nat) :
      total (fun i ↦ g i + h i) a = total g a + total h a := by
    induction a with
    | zero => simp [total]
    | succ a ih => simp only [total, ih]; omega
  induction n with
  | zero =>
    simp only [Nat.zero_mul, total]
    suffices ∀ m, total (fun _ ↦ 0) m = 0 from (this q).symm
    intro m
    induction m with
    | zero => rfl
    | succ m ih => simp [total, ih]
  | succ n ih =>
    rw [Nat.succ_mul, append, ih]
    simp only [total]
    rw [plus]
    simp only [along, Nat.add_comm]

theorem telescope (a b f g : Nat → Int) (n : Nat) (m r : Int)
    (hf : ∀ i, f i = a i + b i - m - r)
    (hg : ∀ i, a (i+1) + b i - m - r ≤ g i) :
    total f (n+1) ≤ total g n + a 0 + b n - m - r := by
  induction n with
  | zero => simp [total,hf]
  | succ n ih =>
    have h := hg n
    change total f (n+1) + f (n+1) ≤ total g n + g n + a 0 + b (n+1) - m - r
    rw [hf]
    omega

/-- The grid charge at times s, s+q, ... pays all but the boundary terms. -/
theorem phase (A B : (K → Int) → Int) (z : Nat → K → Int) (L q N s : Nat)
    (m r : Int) (hr : r ≤ m) (ha : ∀ x, A x ≤ m) (hb : ∀ y, B y ≤ m)
    (hA : AntitoneCounts A) (hz : Faster z) :
    total (along (fine A B z L m r) q s) (N+1) ≤
      total (along (block A B z q m r) q s) N + (m-r) := by
  let a := along (leftMass A z L r) q s
  let b := along (rightMass B z L m) q s
  have h0 : a 0 ≤ m := by
    simp only [a, along, leftMass]
    split
    · apply ha
    · exact hr
  have hn : b N ≤ m := by
    simp only [b, along, rightMass]
    split
    · apply hb
    · omega
  have calc1 := telescope a b (along (fine A B z L m r) q s)
    (along (block A B z q m r) q s) N m r
  apply Int.le_trans (calc1 ?_ ?_) <;> try omega
  · intro i
    simp only [a,b,along,fine,leftMass,rightMass]
    split <;> omega
  · intro i
    let t := s + i*q
    have hc : A (z (t+q)) ≤ A (fun k ↦ z t k + q) := by
      apply hA
      intro k
      have hw := hz t (t+q) (by omega) k
      omega
    have hbt := hb (z t)
    change leftMass A z L r (s + (i+1)*q) + rightMass B z L m t - m - r ≤ block A B z q m r t
    rw [Nat.succ_mul, ← Nat.add_assoc]
    change leftMass A z L r (t+q) + rightMass B z L m t - m - r ≤ block A B z q m r t
    simp only [leftMass,rightMass,block]
    split <;> split <;> omega


/-- With (N+1)*q available ticks the best phase of N q-tick segments
loses at most q*(m-r) units. The selected segments are ordered. -/
theorem gridUpper (A B : (K → Int) → Int) (z : Nat → K → Int) (L q N : Nat)
    (m r : Int) (hq : 0 < q) (hr : r ≤ m) (ha : ∀ x, A x ≤ m) (hb : ∀ y, B y ≤ m)
    (hA : AntitoneCounts A) (hz : Faster z) (hL : L ≤ (N+1)*q) :
    ∃ s < q, total (fine A B z L m r) L ≤
      (q : Int) * total (along (block A B z q m r) q s) N + (q : Int) * (m-r) ∧
      (∀ i j, i < j → j < N → ∀ k, z (s+i*q) k + q ≤ z (s+j*q) k) := by
  let f := fine A B z L m r
  let g := block A B z q m r
  let vals := fun s ↦ total (along g q s) N
  obtain ⟨s, hs, hbest⟩ := maxGeMean q hq vals
  have pad (a : Nat) (hle : L ≤ a) : total f a = total f L := by
    induction a with
    | zero =>
      have : L = 0 := by omega
      rw [this]
    | succ t ih =>
      by_cases ht : t < L
      · rw [show t+1 = L by omega]
      have hf : f t = 0 := by simp [f, fine, ht]
      rw [total, ih (by omega), hf, Int.add_zero]
  have col : total (fun s ↦ total (along f q s) (N+1)) q ≤
      total (fun s ↦ vals s + (m-r)) q := by
    apply sumLe
    intro t _
    exact phase A B z L q N t m r hr ha hb hA hz
  rw [addUniform, ← tile f, pad _ hL] at col
  refine ⟨s, hs, ?_, ?_⟩
  · change total f L ≤ (q : Int) * vals s + (q : Int) * (m-r)
    omega
  · intro i j hij _ k
    have ht := Nat.mul_le_mul_right q (show i+1 ≤ j by omega)
    rw [Nat.succ_mul] at ht
    have hw := hz (s+i*q) (s+j*q) (by omega) k
    omega

/-- The equality test in the extremal per-segment quadratic bound. -/
theorem peak (h d : Int) (hh : 0 < h) :
    d * max 0 (2*h-d) ≤ h*h ∧ (d * max 0 (2*h-d) = h*h ↔ d = h) := by
  have sq (a : Int) (ha : a ≠ 0) : 0 < a*a := by
    by_cases hp : 0 < a
    · exact Int.mul_pos hp hp
    exact Int.mul_pos_of_neg_of_neg (by omega) (by omega)
  by_cases he : d = h
  · rw [he, show 2*h-h = h by omega, show max 0 h = h by omega]
    omega
  have h1 := sq h (by omega)
  by_cases hz : 2*h-d ≤ 0
  · rw [show max 0 (2*h-d) = 0 by omega, Int.mul_zero]
    omega
  have hp := sq (h-d) (by omega)
  rw [Int.sub_mul,Int.mul_sub,Int.mul_sub,Int.mul_comm h d] at hp
  rw [show max 0 (2*h-d) = 2*h-d by omega, Int.mul_sub, show 2*h = h+h by omega, Int.mul_add]
  omega


def power (h : Int) : List Int → Int
  | [] => 0
  | d :: ds => d * max 0 (2*h-d) + power h ds

theorem prescription (h : Int) (hh : 0 < h) (ds : List Int) :
    power h ds ≤ (ds.length : Int) * (h*h) ∧
    (power h ds = (ds.length : Int) * (h*h) ↔ ∀ d ∈ ds, d = h) := by
  induction ds with
  | nil => simp [power]
  | cons d ds ih =>
    obtain ⟨hle, heq⟩ := peak h d hh
    obtain ⟨hprev, hp⟩ := ih
    simp only [power, List.length_cons, Int.natCast_succ, Int.add_mul, Int.one_mul]
    refine ⟨by omega, ?_⟩
    constructor
    · intro same x hx
      rcases List.mem_cons.mp hx with hx | hx
      · exact hx.trans (heq.mp (by omega))
      exact (hp.mp (by omega)) x hx
    · intro all
      have hhead := heq.mpr (all d (by simp))
      have htail := hp.mpr (fun v hv ↦ all v (by simp [hv]))
      omega

end JointGain

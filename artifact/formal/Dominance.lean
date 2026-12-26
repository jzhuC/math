/-
An independent proof of the positive FD theorem. No mathlib dependency.
We work with integer-valued polymatroids. Clearing denominators gives the
rational statement used for the optimum of every rational Shannon LP.
Bag α denotes a subset of the variable type, represented by a predicate.
An FD is a pair of an antecedent predicate and one variable.
-/
import Std

namespace JoinBounds
open Classical
noncomputable section

variable {α : Type}
abbrev Bag (α : Type) := α → Prop
def botB : Bag α := fun _ => False
def joinB (S T : Bag α) : Bag α := fun v => S v ∨ T v
def addB (v : α) (S : Bag α) : Bag α := fun w => w = v ∨ S w
def sub (S T : Bag α) := ∀ ⦃v : α⦄, S v → T v
def memB (xs : List α) : Bag α := fun v => v ∈ xs
def hits (S B : Bag α) := ∃ v, S v ∧ B v

structure Poly (α : Type) where
  h : Bag α → Int
  normalized : h botB = 0
  mono : ∀ {S T}, sub S T → h S ≤ h T
  dr : ∀ (x) {S T}, sub S T → h (addB x T) - h T ≤ h (addB x S) - h S

variable (f : Poly α)
def det (S : Bag α) (v : α) := f.h (addB v S) = f.h S

theorem inc (S : Bag α) (v : α) : f.h S ≤ f.h (addB v S) :=
  f.mono (fun _ h => Or.inr h)

theorem det_mono {S T : Bag α} {v : α} (d : det f S v) (b : sub S T) :
    det f T v := by
  unfold det at *
  have h := f.dr v b
  have hn := inc f T v
  omega

theorem det_self {S : Bag α} {v : α} (u : S v) : det f S v := by
  have h : sub (addB v S) S := by
    intro w hw
    rcases hw with rfl | r
    · exact u
    · exact r
  exact Int.le_antisymm (f.mono h) (inc f S v)

theorem chain_det {S T : Bag α} {x v : α}
    (b : sub S T) (dv : det f T v) (dx : det f (addB v S) x) :
    det f T x := by
  have e : sub (addB v S) (addB v T) := by
    intro w hw
    exact Or.imp_right (fun a => b a) hw
  have h₁ := det_mono f dx e
  have h₂ : sub (addB x T) (addB x (addB v T)) := by
    intro w hw
    exact Or.imp_right Or.inr hw
  have h₃ := f.mono h₂
  have h₄ := inc f T x
  unfold det at *
  omega

variable (rank : α → Nat) (O : Bag α)
-- One block at x. Hidden predecessors which suffice to reconstruct x
-- given the visible prefix get a copy of this same block.
def support (S : Bag α) (x : α) : Bag α :=
  fun v => v = x ∨ (¬O v ∧ rank v < rank x ∧ det f (addB v S) x)
def layer (S : Bag α) (x : α) (E : Bag α) : Int :=
  if hits E (support f rank O S x) then f.h (addB x S) - f.h S else 0

def cover (E : Bag α) : Bag α → List α → Int
  | _, [] => 0
  | S, x :: xs => layer f rank O S x E + cover E (addB x S) xs

theorem layer_bound (S E : Bag α) (x : α) :
    layer f rank O S x E ≤ (f.h (addB x S) - f.h S) -
    (f.h (joinB (addB x S) E) - f.h (joinB S E)) := by
  have eq : joinB (addB x S) E = addB x (joinB S E) := by
    funext w
    exact propext or_assoc
  rw [eq]
  unfold layer
  split
  next hit =>
    obtain ⟨v,ev,hv⟩ := hit
    have dx : det f (joinB S E) x := by
      rcases hv with rfl | ⟨_,_,h⟩
      · exact det_self f (Or.inr ev)
      · apply det_mono f h
        intro w hw
        rcases hw with rfl | u
        · exact Or.inr ev
        · exact Or.inl u
    unfold det at dx
    omega
  next =>
    have h : sub S (joinB S E) := fun _ a => Or.inl a
    have d := f.dr x h
    omega

theorem cover_bound (E S : Bag α) (xs : List α) :
    cover f rank O E S xs ≤ f.h (joinB S E) - f.h S := by
  induction xs generalizing S with
  | nil =>
    have h : sub S (joinB S E) := fun _ a => Or.inl a
    have d := f.mono h
    simp only [cover]
    omega
  | cons x xs ih =>
    simp only [cover]
    have a := layer_bound f rank O S E x
    have b := ih (addB x S)
    omega

theorem cover_out (S : Bag α) (xs : List α)
    (same : ∀ v, O v ↔ S v ∨ v ∈ xs) :
    cover f rank O O S xs = f.h O - f.h S := by
  induction xs generalizing S with
  | nil =>
    have eq : O = S := by
      funext v
      apply propext
      simpa using same v
    simp [cover,eq]
  | cons x xs ih =>
    have hit : hits O (support f rank O S x) :=
      ⟨x,(same x).mpr (Or.inr (List.mem_cons_self)),Or.inl rfl⟩
    have same' : ∀ v, O v ↔ (addB x S) v ∨ v ∈ xs := by
      intro v
      rw [same,List.mem_cons]
      unfold addB
      simp only [or_assoc, or_left_comm, or_comm]
    simp only [cover,layer,if_pos hit]
    have d := ih (addB x S) same'
    omega

def atMostOneHidden (U : Bag α) :=
  ∀ ⦃w z : α⦄, U w → ¬O w → U z → ¬O z → w = z

def valid (U : Bag α) (v : α) :=
  det f U v ∧ (∀ w, U w → rank w < rank v) ∧ atMostOneHidden O U

theorem hit_or_zero {S U : Bag α} {x v : α}
    (prefixOk : ∀ w, O w → rank w < rank x → S w)
    (fd : valid f rank O U v) (hv : support f rank O S x v) :
    hits U (support f rank O S x) ∨ det f S x := by
  obtain ⟨dv,top,one⟩ := fd
  have before : ∀ w, U w → rank w < rank x := by
    intro w uw
    rcases hv with rfl | ⟨_,earlier,_⟩
    · exact top w uw
    · exact Nat.lt_trans (top w uw) earlier
  have infer : ∀ T, sub S T → sub U T → det f T x := by
    intro T st ut
    have dt := det_mono f dv ut
    rcases hv with rfl | ⟨_,_,dx⟩
    · exact dt
    · exact chain_det f st dt dx
  by_cases b : ∃ z, U z ∧ ¬O z
  · obtain ⟨z,uz,notO⟩ := b
    left
    refine ⟨z,uz,Or.inr ⟨notO,before z uz,?_⟩⟩
    apply infer (addB z S) (fun _ h => Or.inr h)
    intro w uw
    by_cases ow : O w
    · exact Or.inr (prefixOk w ow (before w uw))
    · exact Or.inl (one uw ow uz notO)
  · right
    apply infer S (fun _ h => h)
    intro w uw
    have ow : O w := by
      apply Classical.byContradiction
      intro c
      exact b ⟨w,uw,c⟩
    exact prefixOk w ow (before w uw)

theorem layer_fd {S U : Bag α} {x v : α}
    (prefixOk : ∀ w, O w → rank w < rank x → S w) (fd : valid f rank O U v) :
    layer f rank O S x (addB v U) = layer f rank O S x U := by
  unfold layer
  by_cases hit : hits U (support f rank O S x)
  · have hit' : hits (addB v U) (support f rank O S x) := by
      obtain ⟨w,uw,sw⟩ := hit
      exact ⟨w,Or.inr uw,sw⟩
    rw [if_pos hit',if_pos hit]
  rw [if_neg hit]
  split
  next h =>
    obtain ⟨w,hw,sw⟩ := h
    rcases hw with rfl | u
    · have zero := (hit_or_zero f rank O prefixOk fd sw).resolve_left hit
      unfold det at zero
      omega
    · exact False.elim (hit ⟨w,u,sw⟩)
  next => rfl

theorem cover_fd (S : Bag α) (xs : List α)
    (same : ∀ v, O v ↔ S v ∨ v ∈ xs)
    (sorted : xs.Pairwise (fun x y => rank x < rank y))
    {U : Bag α} {v : α} (fd : valid f rank O U v) :
    cover f rank O (addB v U) S xs = cover f rank O U S xs := by
  induction xs generalizing S with
  | nil => rfl
  | cons x xs ih =>
    obtain ⟨first,rest⟩ := List.pairwise_cons.mp sorted
    have pref : ∀ w, O w → rank w < rank x → S w := by
      intro w ow lt
      rcases (same w).mp ow with h | h
      · exact h
      · rcases List.mem_cons.mp h with rfl | m
        · exact False.elim ((Nat.lt_irrefl _) lt)
        · exact False.elim ((Nat.lt_asymm lt) (first w m))
    have same' : ∀ w, O w ↔ addB x S w ∨ w ∈ xs := by
      intro w
      rw [same,List.mem_cons]
      unfold addB
      simp only [or_assoc, or_left_comm, or_comm]
    simp only [cover,layer_fd f rank O pref fd,ih (addB x S) same' rest]

-- The actual conclusion: the same sum of nonnegative block functions
-- simultaneously dominates in the downward direction, preserves the output,
-- and respects every eligible FD, with no dependence on the atom budgets.
theorem dominance (xs : List α)
    (sorted : xs.Pairwise (fun x y => rank x < rank y)) :
    let V := memB xs
    let g := fun E => cover f rank V E botB xs
    (∀ E, g E ≤ f.h E) ∧ g V = f.h V ∧
      (∀ U v, valid f rank V U v → g (addB v U) = g U) := by
  dsimp only
  have same : ∀ w, memB xs w ↔ botB w ∨ w ∈ xs := by simp [memB,botB]
  constructor
  · intro E
    have h := cover_bound f rank (memB xs) E botB xs
    have eq : joinB botB E = E := by
      funext v
      simp [joinB,botB]
    simpa [eq,f.normalized] using h
  constructor
  · simpa [f.normalized] using cover_out f rank (memB xs) botB xs same
  · intro U v fd
    exact cover_fd f rank (memB xs) botB xs same sorted fd


-- Make the representation as a finite nonnegative combination explicit.
abbrev Blocks (α : Type) := List (Bag α × Int)
def present (E : Bag α) : Blocks α → Int
  | [] => 0
  | (B, w) :: bs => (if hits E B then w else 0) + present E bs

def decompose : Bag α → List α → Blocks α
  | _, [] => []
  | S, x :: xs =>
    (support f rank O S x, f.h (addB x S) - f.h S) :: decompose (addB x S) xs

theorem physical (S : Bag α) (xs : List α) :
    (decompose f rank O S xs).length = xs.length ∧
    (∀ entry ∈ decompose f rank O S xs, 0 ≤ entry.2) ∧
    (∀ E, present E (decompose f rank O S xs) = cover f rank O E S xs) := by
  induction xs generalizing S with
  | nil => simp [decompose,present,cover]
  | cons x xs ih =>
    obtain ⟨len,nn,ev⟩ := ih (addB x S)
    constructor
    · simp only [decompose,List.length_cons,len]
    constructor
    · intro entry inside
      simp only [decompose,List.mem_cons] at inside
      rcases inside with rfl | old
      · have h := inc f S x
        dsimp
        omega
      · exact nn entry old
    · intro E
      simp only [decompose,present,cover,ev,layer]

theorem one_hidden (xs : List α) (z : α)
    (onlyZ : ∀ v, v ∉ xs → v = z)
    (sorted : xs.Pairwise (fun x y => rank x < rank y)) :
    ∃ bs : Blocks α, bs.length = xs.length ∧
      (∀ entry ∈ bs, 0 ≤ entry.2) ∧
      (∀ E, present E bs ≤ f.h E) ∧
      present (memB xs) bs = f.h (memB xs) ∧
      (∀ U v, det f U v → (∀ w, U w → rank w < rank v) →
        present (addB v U) bs = present U bs) := by
  obtain ⟨n,p,e⟩ := physical f rank (memB xs) botB xs
  obtain ⟨bound,output,fd⟩ := dominance f rank xs sorted
  refine ⟨decompose f rank (memB xs) botB xs,n,p,?_,?_,?_⟩
  · intro E
    rw [e]
    exact bound E
  · rw [e]
    exact output
  · intro U v d earlier
    rw [e,e]
    apply fd U v
    refine ⟨d,earlier,?_⟩
    intro x y _ nx _ ny
    exact (onlyZ x nx).trans (onlyZ y ny).symm

end
end JoinBounds
#print axioms JoinBounds.dominance
#print axioms JoinBounds.physical
#print axioms JoinBounds.one_hidden

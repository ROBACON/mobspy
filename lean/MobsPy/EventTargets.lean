import MobsPy.FamilyModel

/-! Which right-hand side a single event assigns to each concrete species. -/
namespace MobsPy.EventTargets
open FamilyModel

inductive Target where
  | wildcard (keys : List String)
  | specific (key : String)
  deriving DecidableEq

structure Entry where
  target : Target
  quantity : String
  deriving DecidableEq

def Entry.wildcard (e : Entry) : Bool := match e.target with
  | .wildcard _ => true
  | .specific _ => false

def Entry.targets (e : Entry) : List String := match e.target with
  | .wildcard ks => ks
  | .specific k => [k]

abbrev Render := String → String → String

/-- All selects every completion of the query. A specific assignment uses the
default coordinate on each unspecified axis. -/
structure Declaration where
  owner : String
  query : Query
  wildcard : Bool
  quantity : String

def resolve (stocks : List Stock) (d : Declaration) : Option Entry := do
  let s ← stocks.find? (fun stock => stock.name == d.owner)
  guard (s.valid && s.accepts d.query)
  let keys := (variants s d.query d.wildcard).map Variant.id
  if d.wildcard then return ⟨.wildcard keys, d.quantity⟩
  let [key] := keys | none
  return ⟨.specific key, d.quantity⟩

abbrev Matches (e : Entry) (wild : Bool) (key : String) := e.wildcard = wild ∧ key ∈ e.targets

/-- Last matching declaration within one priority level. -/
def choose (wild : Bool) (key : String) (es : List Entry) (prior : Option String) :=
  es.foldl (fun old e => if Matches e wild key then some e.quantity else old) prior

def winner (es : List Entry) (key : String) := choose false key es (choose true key es none)



theorem choose_absent (h : ∀ e ∈ es, ¬Matches e wild key) (old) :
    choose wild key es old = old := by
  induction es generalizing old with
  | nil => rfl
  | cons e es ih =>
    have absent := h e (by simp)
    simpa [choose, absent] using ih (fun x hx => h x (by simp [hx])) old

private theorem choose_agrees (h : ∀ e ∈ es, Matches e wild key → e.quantity = q) :
    choose wild key es (some q) = some q := by
  induction es with
  | nil => rfl
  | cons e es ih =>
    have tail := ih (fun x hx => h x (by simp [hx]))
    by_cases hit : Matches e wild key
    · simpa [choose, hit, h e (by simp) hit] using tail
    · simpa [choose, hit] using tail

theorem choose_present (found : ∃ e ∈ es, Matches e wild key)
    (agree : ∀ e ∈ es, Matches e wild key → e.quantity = q) (old) :
    choose wild key es old = some q := by
  induction es generalizing old with
  | nil => simp at found
  | cons e es ih =>
    have tail := fun x (hx : x ∈ es) => agree x (List.mem_cons_of_mem _ hx)
    by_cases hit : Matches e wild key
    · change choose wild key es (if Matches e wild key then some e.quantity else old) = some q
      rw [ite_eq_left hit, agree e (by simp) hit]
      exact choose_agrees tail
    · have h : ∃ x ∈ es, Matches x wild key := by
        obtain ⟨x,hx,hm⟩ := found
        exact ⟨x, (List.mem_cons.mp hx).resolve_left (fun eq => hit (eq ▸ hm)), hm⟩
      simpa [choose, hit] using ih h tail old

/-- Reordering declarations cannot change a target if all matching declarations
at each priority level agree on its quantity. -/
theorem winner_perm (perm : xs.Perm ys)
    (agree : ∀ w, ∀ e ∈ xs, ∀ f ∈ xs, Matches e w key → Matches f w key → e.quantity = f.quantity) :
    winner xs key = winner ys key := by
  have same (w : Bool) (old : Option String) : choose w key xs old = choose w key ys old := by
    by_cases hit : ∃ e ∈ xs, Matches e w key
    · obtain ⟨e,he,hm⟩ := hit
      rw [choose_present ⟨e,he,hm⟩ (fun f hf mf => agree w f hf e he mf hm),
        choose_present ⟨e,perm.mem_iff.mp he,hm⟩ (fun f hf mf => agree w f (perm.mem_iff.mpr hf) e he mf hm)]
    · have noneMatch : ∀ e ∈ xs, ¬Matches e w key := fun e he hm => hit ⟨e,he,hm⟩
      rw [choose_absent noneMatch, choose_absent (fun e h => noneMatch e (perm.mem_iff.mpr h))]
  unfold winner
  rw [same true none, same false]

abbrev Rows := List (String × String)

/-- Compare the entire export, including multiplicity and unexpected targets. -/
def check (es : List Entry) (render : Render) (rows : Rows) : Bool :=
  let keys := es.flatMap Entry.targets ++ rows.map Prod.fst
  decide (rows.map Prod.fst).Nodup && keys.all fun k =>
    rows.lookup k == (winner es k).map (render k)

theorem checked {es render rows} (accepted : check es render rows = true) :
    (rows.map Prod.fst).Nodup ∧ ∀ k, rows.lookup k = (winner es k).map (render k) := by
  obtain ⟨distinct,values⟩ := Bool.and_eq_true_iff.mp accepted
  refine ⟨of_decide_eq_true distinct, fun k => ?_⟩
  by_cases covered : k ∈ es.flatMap Entry.targets ++ rows.map Prod.fst
  · exact eq_of_beq (List.all_eq_true.mp values k covered)
  · have absent (w : Bool) : ∀ e ∈ es, ¬Matches e w k := by
      intro e he hm
      exact covered (List.mem_append_left _ (List.mem_flatMap.mpr ⟨e,he,hm.2⟩))
    have noRow : rows.lookup k = none := List.lookup_eq_none_iff.mpr (by
      intro p hp
      apply bne_iff_ne.mpr
      exact fun eq => covered (List.mem_append_right _ (List.mem_map.mpr ⟨p,hp,eq.symm⟩)))
    simp [winner, choose_absent (absent false), choose_absent (absent true), noRow]

end MobsPy.EventTargets

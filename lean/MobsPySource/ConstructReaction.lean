import MobsPySource.ReactionFiring

/-! Source verification of the Python constructor that packs the two sides of
one reaction. All multiplicities in this theorem are nonnegative integers. -/

namespace MobsPySource.ConstructReaction

open PythonFragment CountStoichiometry ReactionFiring MobsPy.Stoichiometry

def constructor : Function :=
  pythonFromFile% "../../mobspy/compiler/expansion.py" "construct_single_reaction_for_sbml"

private def fields : List String := pythonDataclassFields% "../../mobspy/types.py" "ReactionData"

private def globals : Globals String where
  functionCall := callCounter
  recordFields name := if name = "mobspy.types.ReactionData" then some fields else none

/-- Group the input rows by species, in order of first occurrence. -/
def packedRows (xs : SideInput) : Side :=
  (speciesKeys xs).map fun s => (copies (rows xs) s, s)

def rowValue (row : Nat × String) : Value String := .pair (.integer row.1) (.string row.2)

private def blankRecord (rate : String) : RecordValue String :=
  ((⟨"mobspy.types.ReactionData", fun _ => none⟩ : RecordValue String).set "reactants" (.list [])
    |>.set "products" (.list [])).set "kinetics" (.string rate)

/-- All fields of the record, including the original kinetics string. -/
def packedRecord (reactants products : SideInput) (rate : String) : RecordValue String :=
  ((blankRecord rate).set "reactants" (.list ((packedRows reactants).map rowValue))).set
    "products" (.list ((packedRows products).map rowValue))

private def argument (xs : SideInput) : Value String := .list (xs.map Entry.value)

private def counted (xs : SideInput) : Dictionary String := ⟨speciesKeys xs, expected xs⟩

private theorem lookup_counted (xs : SideInput) (k : String) (hk : k ∈ (counted xs).keys) :
    (counted xs).lookup k = some (copies (rows xs) k : Int) := by
  have present := (expected_isSome xs k).mpr hk
  have total := expected_copies xs k
  cases v : expected xs k <;> simp_all [counted]

/-- The Python call itself, linked to the extracted counter through its imported name. -/
def construct (reactants products : SideInput) (rate : String) :=
  runRecord constructor [argument reactants, argument products, .string rate] globals

/-- Every execution of the extracted constructor returns the independently
specified record, including the order of the rows and all three fields. -/
theorem construct_correct (rs ps : SideInput) (rate : String) :
    construct rs ps rate = some (packedRecord rs ps rate) := by
  let args := [argument rs, argument ps, Value.string rate]
  let start := initial constructor args globals
  let record := blankRecord rate
  let allocated : Frame String := {start.bind "to_return" .recordRef with record := some record}
  let withReactants := allocated.bind "reactant_count_dict" (.dictionary (counted rs))
  let ready := withReactants.bind "product_count_dict" (.dictionary (counted ps))
  obtain ⟨afterR, loopR, localsR, recordR⟩ := exec_appendRows (f := ready) (key := "key")
    (owner := "to_return") (table := "reactant_count_dict") (field := "reactants")
    (d := counted rs) (r := record) (by decide) (by decide) rfl rfl rfl [] rfl _ (lookup_counted rs)
  let filledR := record.set "reactants" (.list ((packedRows rs).map rowValue))
  have filled : afterR.record = some filledR := by simpa [filledR, packedRows, rowValue, counted, Function.comp_def] using recordR
  obtain ⟨last, loopP, localsP, recordP⟩ := exec_appendRows (f := afterR) (key := "key")
    (owner := "to_return") (table := "product_count_dict") (field := "products")
    (d := counted ps) (r := filledR) (by decide) (by decide)
    ((localsR _ (by decide)).trans rfl) ((localsR _ (by decide)).trans rfl)
    filled [] rfl _ (lookup_counted ps)
  have finished : last.record = some (packedRecord rs ps rate) := by
    simpa [packedRecord, filledR, record, packedRows, rowValue, counted, Function.comp_def] using recordP
  have returned : last.locals "to_return" = some .recordRef :=
    (localsP _ (by decide)).trans ((localsR _ (by decide)).trans rfl)
  let callee := "mobspy.dsl.species_utils.count_stoichiometry"
  let countReactants := Stmt.assign "reactant_count_dict"
    (.invoke callee (.singleton (.var "reactant_species_string_list")))
  let countProducts := Stmt.assign "product_count_dict"
    (.invoke callee (.singleton (.var "product_species_string_list")))
  have ranReactantCount : exec countReactants allocated = some withReactants := by
    have readArg : allocated.locals "reactant_species_string_list" = some (argument rs) := rfl
    have unbound : allocated.locals callee = none := rfl
    have reactantCall : allocated.globals.functionCall callee [argument rs] = some (.dictionary (counted rs)) :=
      congrArg (Option.map Value.dictionary) (count_dictionary_correct rs)
    simp [countReactants, exec, eval, readArg, unbound, reactantCall, withReactants]
  have ranProductCount : exec countProducts withReactants = some ready := by
    have readArg : withReactants.locals "product_species_string_list" = some (argument ps) := rfl
    have unbound : withReactants.locals callee = none := rfl
    have productCall : withReactants.globals.functionCall callee [argument ps] = some (.dictionary (counted ps)) :=
      congrArg (Option.map Value.dictionary) (count_dictionary_correct ps)
    simp [countProducts, exec, eval, readArg, unbound, productCall, ready]
  have executed : exec constructor.body start = some last := by
    change exec (.seq countReactants (.seq countProducts (.seq (appendRows "key" "reactant_count_dict" "to_return" "reactants")
      (appendRows "key" "product_count_dict" "to_return" "products")))) allocated = some last
    simp [exec, ranReactantCount, ranProductCount, loopR, loopP]
  have called : call constructor args globals = some (.recordRef, last) := by
    change (exec constructor.body start >>= fun st =>
      st.locals "to_return" >>= fun v => some (v, st)) = _
    rw [executed]
    simp [returned]
  change runRecord constructor args globals = _
  simp [runRecord, called, finished]

theorem packedRows_keys (xs : SideInput) : (packedRows xs).map Prod.snd = speciesKeys xs := by
  simp [packedRows, List.map_map, Function.comp_def]

/-- Exactly one row for every occurring species, including a zero-weight species. -/
theorem packedRows_support (xs : SideInput) :
    ((packedRows xs).map Prod.snd).Nodup ∧
    ∀ s, s ∈ (packedRows xs).map Prod.snd ↔ s ∈ xs.map Entry.species := by
  rw [packedRows_keys]
  exact ⟨speciesKeys_nodup xs, mem_speciesKeys xs⟩

private theorem copies_distinct (keys : List String) (distinct : keys.Nodup)
    (amount : String → Nat) (s : String) :
    copies (keys.map fun k => (amount k, k)) s = if s ∈ keys then amount s else 0 := by
  induction keys with
  | nil => simp [copies]
  | cons k ks ih =>
    obtain ⟨fresh, tail⟩ := List.nodup_cons.mp distinct
    by_cases h : s = k
    · subst k
      simp [copies, ih tail, fresh]
    · simp [copies, h, ih tail]

private theorem packed_copies (xs : SideInput) (s : String) :
    copies (packedRows xs) s = copies (rows xs) s := by
  rw [packedRows, copies_distinct _ (speciesKeys_nodup xs)]
  by_cases mem : s ∈ speciesKeys xs
  · simp [mem]
  · simp only [mem, ↓reduceIte]
    symm
    apply copies_absent
    simpa [rows, List.map_map, Function.comp_def, mem_speciesKeys] using mem

/-- Reading the two lists from the returned object gives exactly the same
one-step transition as the original rows for every state, including blockage. -/
theorem construct_preserves_firing (rs ps : SideInput) (rate : String) :
    ∃ (obj : RecordValue String) (emitted : Reaction), construct rs ps rate = some obj ∧
      obj.fields "reactants" = some (.list (emitted.reactants.map rowValue)) ∧
      obj.fields "products" = some (.list (emitted.products.map rowValue)) ∧
      obj.fields "kinetics" = some (.string rate) ∧
      ∀ before, fire emitted before = fire ⟨rows rs, rows ps⟩ before := by
  refine ⟨packedRecord rs ps rate, ⟨packedRows rs, packedRows ps⟩,
    construct_correct rs ps rate, rfl, rfl, rfl, fun before => accepted_fire ?_ before⟩
  apply Bool.and_eq_true_iff.mpr
  exact ⟨(sameSide_iff _ _).mpr (fun s => (packed_copies rs s).symm),
         (sameSide_iff _ _).mpr (fun s => (packed_copies ps s).symm)⟩

end MobsPySource.ConstructReaction

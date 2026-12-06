import Std

/-! A reversible spelling of SBML species identifiers. The common case uses the
historical separator. The fallback reserves `_u` for an underscore and `_s` for a boundary. -/

namespace MobsPy.Identifier

def legacy (parts : List String) := String.intercalate "_dot_" parts

private def marker := "MobsPy_dot_0_".toList

namespace Escaped

def component : List Char → List Char
  | [] => []
  | c :: cs => if c = '_' then '_' :: 'u' :: component cs else c :: component cs

def rest : List (List Char) → List Char
  | [] => []
  | p :: ps => '_' :: 's' :: (component p ++ rest ps)

/-- Read the first component and all subsequent components in a single pass. -/
def read : List Char → List Char × List (List Char)
  | [] => ([], [])
  | '_' :: 's' :: cs => let (p, ps) := read cs; ([], p :: ps)
  | '_' :: 'u' :: cs => let (p, ps) := read cs; ('_' :: p, ps)
  | c :: cs => let (p, ps) := read cs; (c :: p, ps)

theorem read_component (p wire : List Char) :
    read (component p ++ wire) = (p ++ (read wire).1, (read wire).2) := by
  induction p with
  | nil => simp [component]
  | cons c cs ih =>
    by_cases h : c = '_'
    · subst c
      simp [component, read, ih]
    · simp [component, h, read, ih]

theorem read_rest (ps : List (List Char)) : read (rest ps) = ([], ps) := by
  induction ps with
  | nil => rfl
  | cons p ps ih => simp [rest, read, read_component, ih]

end Escaped

def encode (family : String) (labels : List String) : String :=
  let parts := family :: labels
  let id := legacy parts
  if !marker.isPrefixOf id.toList && id.splitOn "_dot_" == parts then id
  else String.ofList (marker ++ Escaped.component family.toList ++ Escaped.rest (labels.map String.toList))

def decode (id : String) : List String :=
  if marker.isPrefixOf id.toList then
    let (p, ps) := Escaped.read (id.toList.drop marker.length)
    (p :: ps).map String.ofList
  else id.splitOn "_dot_"

/-- Every family and every list of characteristic labels survive serialization. -/
theorem roundTrip (family : String) (labels : List String) :
    decode (encode family labels) = family :: labels := by
  simp only [encode]
  split
  · rename_i h
    simp only [Bool.and_eq_true, Bool.not_eq_true', beq_iff_eq] at h
    simp [decode, h.1, h.2]
  · simp [decode, List.append_assoc, List.isPrefixOf_iff_prefix, Escaped.read_component,
      Escaped.read_rest, List.map_map, Function.comp_def]

/-- Consequently equal identifiers denote equal source species. -/
theorem injective {a b : String} {xs ys : List String} (h : encode a xs = encode b ys) :
    a = b ∧ xs = ys := by
  have eq := congrArg decode h
  simpa only [roundTrip, List.cons.injEq] using eq

end MobsPy.Identifier

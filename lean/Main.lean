import NavierStokesKernel
import ResidualObstruction.SceneClosureCommon

#check @ResidualObstruction.chiral_surplus_one_half_closure
#check @ResidualObstruction.ns_equal_length_sign_placement_dichotomy
#check @ResidualObstruction.stereoscopic_sum_diff_coboundary_and_local_shift_separation
#check @ResidualObstruction.mask61_visible_zero_full_carry_and_five_component_involution

def main : IO Unit := do
  let weight := NavierStokesKernel.waleffeCritWeight 3 4 5
  let same := weight 1 1 1
  let mixed := weight 1 1 (-1)
  let reversed := weight (-1) (-1) 1
  if (same, mixed, reversed) != (0, -10, 10) then
    throw <| IO.userError s!"Unexpected critical weights: {(same, mixed, reversed)}"
  IO.println s!"Triad lengths (3,4,5): critical weights +++ = {same}, ++- = {mixed}, --+ = {reversed}."

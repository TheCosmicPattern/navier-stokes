import NavierStokesKernel

def main : IO Unit := do
  let weight := NavierStokesKernel.waleffeCritWeight 3 4 5
  let same := weight 1 1 1
  let mixed := weight 1 1 (-1)
  let reversed := weight (-1) (-1) 1
  if (same, mixed, reversed) != (0, -10, 10) then
    throw <| IO.userError s!"Unexpected critical weights: {(same, mixed, reversed)}"
  IO.println s!"Triad lengths (3,4,5): critical weights +++ = {same}, ++- = {mixed}, --+ = {reversed}."

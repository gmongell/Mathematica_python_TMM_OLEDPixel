(* Parallel evaluation helper for independent parameter sweeps.
   Load with: Get[FileNameJoin[{NotebookDirectory[], "Mathematica", "ParallelSweep.wl"}]]
*)

BeginPackage["OLEDParallel`"];

ParallelSweep::usage =
  "ParallelSweep[f, values] evaluates f over values using Wolfram subkernels.";

Begin["`Private`"];

Options[ParallelSweep] = {Method -> "CoarsestGrained"};

ParallelSweep[_, {}, OptionsPattern[]] := {};

ParallelSweep[f_, values_List, OptionsPattern[]] := Module[{},
  If[Length[Kernels[]] == 0, LaunchKernels[]];
  DistributeDefinitions[f];
  ParallelMap[f, values, Method -> OptionValue[Method]]
];

End[];
EndPackage[];

(* test_diagnostics.sml -- chain diagnostics and acceptance rate.

   The diagnostics are thin, faithful wrappers over the vendored `sml-stats`:
   `coordinate i` projects a chain onto its i-th coordinate, `mean`/`variance`
   then call `Stats.mean`/`Stats.variance` on that series, and `dropBurnIn`
   trims a prefix. We pin them against hand-built chains (exact `Stats` values,
   compared to a tight epsilon) and against `Stats` directly.

   The acceptance rate of a random-walk Metropolis sampler on a smooth target
   must lie strictly inside (0, 1): a positive proposal width means some
   proposals are rejected (rate < 1) and, for a reasonable width, many are
   accepted (rate > 0). `acceptanceRate` itself is just accepted/steps. *)

structure DiagnosticsTests =
struct
  open Support
  structure M = Mcmc

  (* A tiny, fully explicit chain: three 2-D points. *)
  val chain = [ [1.0, 10.0], [2.0, 20.0], [3.0, 30.0] ]

  fun logTarget xs = case xs of [x] => ~0.5 * x * x | _ => raise Fail "1-D"

  fun run () =
    let
      val () = Harness.section "diagnostics: coordinate projection"
      val c0 = M.coordinate 0 chain
      val c1 = M.coordinate 1 chain
      val () = checkApprox "coord 0 head" (1.0, List.nth (c0, 0))
      val () = checkApprox "coord 0 last" (3.0, List.nth (c0, 2))
      val () = checkApprox "coord 1 head" (10.0, List.nth (c1, 0))
      val () = Harness.checkInt "coordinate series length = chain length"
                 (3, List.length c0)

      val () = Harness.section "diagnostics: mean/variance agree with sml-stats"
      val () = checkApprox "mean coord 0 = Stats.mean" (Stats.mean c0, M.mean 0 chain)
      val () = checkApprox "variance coord 0 = Stats.variance"
                 (Stats.variance c0, M.variance 0 chain)
      val () = checkApprox "mean coord 0 = 2.0" (2.0, M.mean 0 chain)

      val () = Harness.section "diagnostics: dropBurnIn"
      val trimmed = M.dropBurnIn 1 chain
      val () = Harness.checkInt "dropBurnIn 1 leaves 2 points" (2, List.length trimmed)
      val () = checkApprox "dropBurnIn keeps the tail (coord 0 head = 2.0)"
                 (2.0, List.nth (M.coordinate 0 trimmed, 0))
      val () = Harness.checkInt "dropBurnIn beyond length -> empty"
                 (0, List.length (M.dropBurnIn 99 chain))

      val () = Harness.section "diagnostics: acceptanceRate arithmetic"
      val () = checkApprox "accepted/steps = 0.5" (0.5, M.acceptanceRate { accepted = 5, steps = 10 })
      val () = checkApprox "accepted/steps = 0.0" (0.0, M.acceptanceRate { accepted = 0, steps = 10 })
      val () = checkApprox "accepted/steps = 1.0" (1.0, M.acceptanceRate { accepted = 10, steps = 10 })
      val () = Harness.checkRaises "acceptanceRate with steps <= 0 raises"
                 (fn () => M.acceptanceRate { accepted = 0, steps = 0 })

      val () = Harness.section "diagnostics: invalid arguments raise Mcmc"
      fun rejected f = (ignore (f ()); false) handle M.Mcmc _ => true | _ => false
      val () = Harness.check "coordinate index = dimension"
                 (rejected (fn () => M.coordinate 2 chain))
      val () = Harness.check "negative coordinate index"
                 (rejected (fn () => M.coordinate ~1 chain))
      val () = Harness.check "mean of an empty chain"
                 (rejected (fn () => M.mean 0 (M.dropBurnIn 99 chain)))
      val () = Harness.check "variance of an empty chain"
                 (rejected (fn () => M.variance 0 []))
      val () = Harness.check "variance of one point"
                 (rejected (fn () => M.variance 0 [[1.0]]))
      val () = checkApprox "mean of one point" (1.0, M.mean 0 [[1.0]])
      val () = Harness.check "accepted > steps"
                 (rejected (fn () => M.acceptanceRate { accepted = 11, steps = 10 }))
      val () = Harness.check "accepted < 0"
                 (rejected (fn () => M.acceptanceRate { accepted = ~1, steps = 10 }))

      val () = Harness.section "diagnostics: empirical acceptance rate in (0,1)"
      val seed = SplitMix64.seed 0wxFACEFEED
      val ({ accepted, ... }, _) =
        M.metropolisWithAccepts
          { logTarget = logTarget, proposalStdev = 2.4, init = [0.0], steps = 5000 }
          seed
      val rate = M.acceptanceRate { accepted = accepted, steps = 5000 }
      val () = Harness.check "acceptance rate > 0" (rate > 0.0)
      val () = Harness.check "acceptance rate < 1" (rate < 1.0)
      val () = Harness.check "accepted count within [0, steps]"
                 (accepted >= 0 andalso accepted <= 5000)

      val () = Harness.section "diagnostics: accepted count is reproducible"
      val ({ accepted = acc2, ... }, _) =
        M.metropolisWithAccepts
          { logTarget = logTarget, proposalStdev = 2.4, init = [0.0], steps = 5000 }
          (SplitMix64.seed 0wxFACEFEED)
      val () = Harness.checkInt "same seed -> same accepted count" (accepted, acc2)

      val () = Harness.section "vendored code: Normal.cdf and Pcg32"
      (* expected values from Python's math.erfc *)
      val () =
        List.app
          (fn (name, z, p) =>
             Harness.check ("standard normal cdf at " ^ name)
               (Real.abs (Stats.Normal.cdf { mu = 0.0, sigma = 1.0 } z / p - 1.0) <= 1E~12))
          [ ("-10", ~10.0, 7.619853024160593E~24), ("-6", ~6.0, 9.865876450377014E~10)
          , ("-2.9", ~2.9, 0.0018658133003840378), ("-2.8", ~2.8, 0.0025551303304279377)
          , ("-1", ~1.0, 0.15865525393145705), ("0", 0.0, 0.5)
          , ("0.5", 0.5, 0.691462461274013), ("1.96", 1.96, 0.9750021048517795)
          , ("5", 5.0, 0.9999997133484281) ]
      val () = Harness.check "limits at the infinities"
                 (Real.== (Stats.Normal.cdf { mu = 0.0, sigma = 1.0 } Real.negInf, 0.0)
                  andalso Real.== (Stats.Normal.cdf { mu = 0.0, sigma = 1.0 } Real.posInf, 1.0))
      (* Pcg32 yields 32 bits; real01 used to read them as the low half of 64,
         so that every draw was below 2^-32 *)
      fun draws (0, _, acc) = acc
        | draws (n, s, acc) =
            let val (x, s') = Pcg32.real01 s in draws (n - 1, s', x :: acc) end
      val us = draws (1000, Pcg32.seed 0w42, [])
      val () = Harness.check "Pcg32.real01 fills [0,1)"
                 (List.all (fn u => u >= 0.0 andalso u < 1.0) us
                  andalso Real.abs (Stats.mean us - 0.5) < 0.05)
    in
      ()
    end
end

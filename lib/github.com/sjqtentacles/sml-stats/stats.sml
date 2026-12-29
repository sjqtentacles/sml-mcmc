(* stats.sml (vendored subset for sml-mcmc)

   Implementation of `STATS` as a functor over a `sml-prng` RANDOM generator,
   plus a default `Stats` instantiated with SplitMix64. This is the descriptive
   subset of the upstream `sml-stats` library (the part `sml-mcmc` uses for
   chain diagnostics); see stats.sig for what is and is not vendored here.

   Everything is Basis-library `real`/`int` arithmetic threaded through pure
   helpers, so results are deterministic and identical under MLton and
   Poly/ML. The only non-elementary piece is `erfc`, used by the normal
   cdf. *)

functor StatsFn (R : RANDOM) :> STATS where type rng = R.state =
struct
  type rng = R.state

  exception Empty
  exception BadParam of string

  (* conditions are written so that a NaN parameter fails them *)
  fun require (ok, what) = if ok then () else raise BadParam what

  val pi = Math.pi

  (* ---- descriptive statistics ---- *)

  fun sum xs = List.foldl (op +) 0.0 xs

  fun count xs = real (List.length xs)

  fun mean xs =
    case xs of
      [] => raise Empty
    | _  => sum xs / count xs

  (* Sum of squared deviations from the mean. *)
  fun ss xs =
    let val m = mean xs
    in List.foldl (fn (x, acc) => acc + (x - m) * (x - m)) 0.0 xs end

  fun variancePop xs =
    case xs of [] => raise Empty | _ => ss xs / count xs

  fun variance xs =
    case xs of
      []  => raise Empty
    | [_] => raise Empty
    | _   => ss xs / (count xs - 1.0)

  fun stddevPop xs = Math.sqrt (variancePop xs)
  fun stddev xs = Math.sqrt (variance xs)

  (* Ascending merge sort on a real list (Basis-only, stable). *)
  fun sorted xs =
    let
      fun merge ([], ys) = ys
        | merge (xs, []) = xs
        | merge (x :: xs, y :: ys) =
            if x <= y then x :: merge (xs, y :: ys)
            else y :: merge (x :: xs, ys)
      fun split [] = ([], [])
        | split [a] = ([a], [])
        | split (a :: b :: rest) =
            let val (l, r) = split rest in (a :: l, b :: r) end
      fun msort [] = []
        | msort [a] = [a]
        | msort ys =
            let val (l, r) = split ys
            in merge (msort l, msort r) end
    in
      msort xs
    end

  fun minimum xs =
    case xs of [] => raise Empty | y :: ys => List.foldl Real.min y ys
  fun maximum xs =
    case xs of [] => raise Empty | y :: ys => List.foldl Real.max y ys

  (* Linear-interpolation quantile (R/NumPy "type 7"). *)
  fun quantile q xs =
    case xs of
      [] => raise Empty
    | _  =>
        let
          val () = require (q >= 0.0 andalso q <= 1.0, "quantile: q must be in [0,1]")
          val arr = Array.fromList (sorted xs)
          val n = Array.length arr
          val h = real (n - 1) * q
          val lo = Real.floor h
          val frac = h - real lo
          val xl = Array.sub (arr, lo)
        in
          if lo + 1 < n
          then xl + frac * (Array.sub (arr, lo + 1) - xl)
          else xl
        end

  fun median xs = quantile 0.5 xs

  (* ---- special functions ---- *)

  (* Complementary error function. Upstream takes it from sml-specfun, which is
     not vendored here. Below 2, 1 - erf x from the series
       erf x = 2/sqrt pi * e^(-x^2) * sum_n 2^n x^(2n+1) / (1*3*...*(2n+1));
     from 2 on, where that would cancel, the continued fraction
       erfc x = e^(-x^2) / (x sqrt pi) * 1/(1 + v/(1 + 2v/(1 + 3v/(1 + ...))))
     with v = 1/(2x^2), evaluated from term 100 back. *)
  fun erfc x =
    if x < 0.0 then 2.0 - erfc (~x)
    else if x < 2.0 then
      let
        fun series (n, term, acc) =
          let val acc' = acc + term
          in
            if Real.== (acc, acc') then acc
            else series (n + 1.0, term * 2.0 * x * x / (2.0 * n + 3.0), acc')
          end
      in
        1.0 - 2.0 / Math.sqrt pi * Math.exp (~(x * x)) * series (0.0, x, 0.0)
      end
    else
      let
        val v = 0.5 / (x * x)
        fun back (k, acc) =
          if k < 1 then acc else back (k - 1, 1.0 + real k * v / acc)
      in
        Math.exp (~(x * x)) / (x * Math.sqrt pi * back (100, 1.0))
      end

  (* ---- distributions ---- *)

  structure Normal =
  struct
    type param = { mu : real, sigma : real }

    fun check { mu, sigma } =
      ( require (Real.isFinite mu, "Normal: mu must be finite")
      ; require (sigma > 0.0, "Normal: sigma must be > 0") )

    fun pdf (par as { mu, sigma }) x =
      let
        val () = check par
        val z = (x - mu) / sigma
      in Math.exp (~0.5 * z * z) / (sigma * Math.sqrt (2.0 * pi)) end

    fun cdf (par as { mu, sigma }) x =
      ( check par
      (* erfc, not 1 + erf, which cancels in the lower tail *)
      ; 0.5 * erfc ((mu - x) / (sigma * Math.sqrt 2.0)) )

    (* Box-Muller: two uniforms -> one standard normal. *)
    fun sample (par as { mu, sigma }) s =
      let
        val () = check par
        val (u1, s1) = R.real01 s
        val (u2, s2) = R.real01 s1
        (* guard ln 0 at the open end of [0,1) *)
        val u1' = if u1 <= 0.0 then 1.0E~300 else u1
        val z = Math.sqrt (~2.0 * Math.ln u1') * Math.cos (2.0 * pi * u2)
      in
        (mu + sigma * z, s2)
      end
  end
end

(* Default instantiation: deterministic SplitMix64 sampling. *)
structure Stats = StatsFn (SplitMix64)

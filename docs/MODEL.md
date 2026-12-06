# Mathematical model and event conventions

## Chemistry, metabolism and capture

The domain is Ω = ∏ [0,Lⱼ], with one to three axes and zero normal derivative on each face. U consists of m free chemical concentrations followed by N biomass concentrations. Each is expressed as conditional mass per unit domain measure. A population has one set of averaged traits and one fixed food signature q. Internal metabolite fields are outside this model.

    ∂t U = D ΔU + R(U;θ),       R = S(θ) v(U;θ)
    vⱼ = rⱼ ∏ over factors l of U_l.

Each reaction has one definition in model.py. Its columns contain net stoichiometric changes; repeated factors raise the kinetic order. Internal columns sum to zero. External sources, chemical losses and population deaths contribute to the open mass balance. For the standard producer P and consumer C, with zero consumer secretion:

    v1 = kP A P,   v2 = kC B C,   v3 = κ aCP affinityC qP P C
    ∂t A = DA ΔA + IA − λA A − v1
    ∂t B = DB ΔB − λB B + ρP v1 − v2 + (1−ηC)v3
    ∂t P = DP ΔP + (1−ρP)v1 − dP P − v3
    ∂t C = DC ΔC + v2 − dC C + ηC v3.

A captured unit of prey yields η units of consumer biomass and 1−η units of its product. W(prey→consumer) is the spatial integral of the local capture flux. ID affects which fields participate. Capture requires an explicitly accessible ordered **type** pair, and self-capture of an ID is excluded. A configured producer→producer entry therefore permits distinct sister IDs of that type to capture each other. The C demonstration deliberately enables that entry. Omit it or set it to zero to study sisters without mutual capture.

## Space, integration and conservation

Use φ_k = ∏ cos(π kⱼ xⱼ/Lⱼ), with 0 ≤ kⱼ ≤ K. The tensor midpoint grid has Gⱼ points per axis. Projection uses the mean of f φ_k times 2 for each nonzero index. For a local polynomial of degree p require 2Gⱼ > (p+1)K. The flat modal order is C order; the last index varies fastest. The configuration controls the PDE dimension (m+N)(K+1)^d. A separate scalar ledger integrates external mass exchange.

    a'ᵢₖ = Project_k(Rᵢ(U)) − Dᵢ νₖ aᵢₖ,     νₖ = Σ (π kⱼ/Lⱼ)²
    M(t) = |Ω| Σᵢ aᵢ₀(t),     residual = M(t) − M(start) − external_exchange(t).

RK45, Radau and BDF integrate intervals between checks and updates with fixed traits. SAVE_DT specifies output cadence, MAX_STEP bounds adaptive steps. Checked negative densities below the configured tolerance stop the solver. Truncated fields are signed approximations.

## Traits, isolation and inheritance

At each evolution tick, for every configured trait of each active population, project θ + h Δt + σ sqrt(Δt) ξ onto the permitted interval. DIRECTED uses only h; STOCHASTIC uses independent normal draws from the ID's seeded stream. No right-hand-side call samples randomness. Updates rebuild reaction coefficients, including release and capture compatibility, and keep the same population count.

At each isolation check, label face-connected components of n > threshold (2/4/6 neighbors). Filter by integrated component mass and closest physical node distance. One-to-one overlap between successive masks preserves the isolation clock. A merge, changed cardinality or ambiguous overlap clears or restarts it. Isolation is observed at check times. On a split, assign all tails using positive weights summing to one. In 1D the weights use smoothed distances to density-weighted centers in cosine coordinates. In higher dimensions they use reflected Gaussian smoothing of Euclidean distance to each mask, in physical units. Project each weighted parent onto the same retained modes. Linearity preserves their sum and zero mode up to roundoff. Individual projected daughter profiles can differ from their targets. Both errors are logged.

Retire the parent, allocate daughter IDs, copy all traits, pathways, diffusion, signature and evolution settings, and restart the ODE with the new dimension. A daughter already fragmented at birth must first cease to meet the separation criteria before its inherited fragment pattern can start another isolation clock. Later independent updates may diverge. In controls with identical fixed traits, population-linear uptake, death and diffusion, and no new inter-daughter interaction, summing the daughters recovers the parent equations.

## Which state does a frame describe?

At an interval endpoint the engine samples the completed integration, updates traits if scheduled, then checks for a split. An ordinary endpoint has the epoch used to integrate it. If a split coincides with an update, the final parent frame has the left epoch; the daughters inherit the parent's newly committed traits and appear in a second frame at the same time. Stage and epoch distinguish these samples. Trait history contains the intermediate parent update. A low integrated biomass flag is diagnostic; it does not deactivate a field.

## Spectral and convergence reports

At each structural stage entry the model freezes that stage's actual traits. Multiple initial guesses search for nonnegative homogeneous roots of R=0 within tolerance. A complex-step Jacobian J gives Aₖ=J−νₖD. Right eigenvectors, pair residuals and modal growth are archived. For a small perturbation exp(Aₖ Δt)δaₖ is compared to a nonlinear fixed-parameter run. New reports include the stage, time, epoch, IDs and parameter snapshot. Later trait epochs inside that stage can have different spectra. The model does not linearize a spatially heterogeneous reference using this formula.

Time convergence refines MAX_STEP; spectral convergence refines K with a common fine time limit. Both use fixed topology and matched random increments. With s(k) nonzero index coordinates, the squared L² error of two finite expansions is |Ω| Σᵢₖ 2^(−s(k))|aᵢₖ−bᵢₖ|² after zero padding. Event sensitivity and reprojection error are measured separately.

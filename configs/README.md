# From the manuscript to a run

Choose CONFIG_FILE in RUN_FROM_JSON.py and press Run. Paths there are relative to this folder. The entire scenario is in the selected JSON. For your own run copy a PAPER file here, rename it, edit its values and select that name. Output Directory is relative to the project root. The PAPER examples are exploratory. For the published numerical settings use the four files in article_validation_inputs/. See the [parameter cross-reference](../docs/PARAMETERS.md) and [manuscript](../docs/paper/evolutionary_metabolism.pdf).

| Question | File(s) |
|---|---|
| Set A, B, P and C in the minimal metabolic–trophic example | PAPER_ABPC.json |
| Study A: change only the producer's release schedule, with predation and speciation disabled | PAPER_A_CONTROL.json, PAPER_A_EVOLVING.json |
| Study B: compare capture disabled/enabled with identical initial fields | PAPER_B_CONTROL.json, PAPER_B_CAPTURE.json |
| Study C: controlled spatial isolation of one parent P | PAPER_ISOLATION_1D.json, PAPER_ISOLATION_2D.json, PAPER_ISOLATION_3D.json |

For physical-coordinate profiles select **PAPER_TWO_ELLIPSES_EVOLUTION_2D.json**, **PAPER_GAUSSIAN_1D.json** or **PAPER_ELLIPSOID_3D.json**. The project README describes the projection-only entry point and every profile parameter.

## Set a field using explicit cosine coefficients

At the top of each file find **Initial fields U(x,t_0)**, then the field name, then **value**. The list contains terms from the manuscript's Galerkin expansion (LaTeX label eq:galerkin_field). A term's k is a multi-index and its a is a signed initial coefficient. Indices are ordered x, y, z. For uniform B=0.2 in 1D use just [{"k":[0],"a":0.2}]. In 2D use [0,0] for the constant term. Include exactly one constant term, even when zero. Any field can use more than one nonconstant mode.

For **P(x,0)=0.25+0.08 cos(2πx/L₁)** enter:

    "P": {
      "value": [{"k":[0],"a":0.25},{"k":[2],"a":0.08}],
      "description":"Producer biomass at the initial time."
    }

P reaches 0.33 at both ends of the line and 0.17 at its center. To make it uniform, delete the second term. To start with more producer biomass everywhere, increase the zero-mode coefficient. To vary B across y in 2D, enter [{"k":[0,0],"a":0.2},{"k":[0,1],"a":0.05}]. A mixed mode [1,1] multiplies two cosines. A sum of independent x and y harmonics needs separate entries [1,0] and [0,1]. In 3D every k has three entries. Each index must fit K and any enabled convergence cutoff. The initial reconstruction is checked on the model grid with the configured negative tolerance. That check is not a continuous positivity certificate.

## Paper notation index

| Manuscript section / equation label | Editable inputs | Meaning |
|---|---|---|
| State variables; eq:domain, eq:state | Space → d, L_ℓ; Free chemicals c_a; Populations n_i | Domain lengths in axis order. Chemical and biomass IDs determine m and N(t₀). |
| Galerkin reduction; eq:galerkin_field, eq:grid_condition | Initial fields → field → k,a; Space → K, G_ℓ | Modal initial data, inclusive cutoff and quadrature resolution. |
| External flows; eq:external | A → I_A, λ_A; P → d_P | Chemical source, chemical loss and population death. Diffusivities enter Eq. (8), p. 2. Initial A and source I_A are independent inputs. |
| Uptake; eq:uptake_rate, eq:uptake_stoich | P → s_P, b_P, k_P, ρ_P | Consumed chemical, released chemical, uptake coefficient, released fraction. For C use the corresponding C suffix. |
| Trophic consumption; eq:predation, eq:trophic_stoich | Trophic Dynamics → κ, a_ij → a_CP; C → affinity_C, η_C; P → q_P | C consumes P. χ_CP=affinity_C q_P; p_CP=κ a_CP χ_CP. The capture coefficient is assigned to this ordered **type** pair and inherited by descendants. |
| Trait updates; eq:trait_update | Trait Evolution → Δt_evo, b_i,h, σ_i,h, [ℓ_h,u_h] | Drift and noise have one row per ID and one value per trait. Here b_i,h is a drift rate; b_P in the population record is a chemical ID. Bounds use the same four trait symbols. |
| Spatial isolation | Spatial Speciation → ε_split, τ_split | Density threshold and required observed duration; mass, distance and check interval are listed beside them. |
| Analysis and numerical verification | Spectral Analysis and Accuracy; Time Integrator | Equilibrium guesses, tested modes, tolerances, reference cutoffs. Root guesses affect the root search only; initial trajectory fields are at the top of the file. |

The reaction fluxes v₁,v₂,v₃, compatibility χ_CP, effective capture p_CP, stoichiometric matrix S and B_crit=d_C/k_C (for positive k_C under the manuscript's no-capture, zero-consumer-release assumptions) are derived quantities. Enter their ingredients. To reproduce the displayed minimal PDE exactly throughout a run, keep ρ_C=0 and its noise and drift at zero, and inspect the capture switch. PAPER_ABPC starts with trait updates disabled to match the fixed minimal system. The original stochastic baseline is in classic/RUN_SETTINGS.json.

The archived input_config.json is the selected source file; run_settings.json contains the resolved numerical parameters. For a paper-format run INITIAL_MODES is the authoritative initial field definition. The classic JSON reader continues to accept v0.2/v0.3 files and their original constant-chemical and single-harmonic biomass inputs. The separation of config inputs into this folder does not relocate historical run artifacts.

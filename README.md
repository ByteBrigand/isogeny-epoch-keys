# Time-lock encryption to a future epoch

## Goal
Encrypt now to epoch `n`. Anyone can encrypt in advance. The decryption key `sk_n`
appears only after `n` epochs of sequential work, is cumulative (no skipping), and is
publicly verifiable. Chain-agnostic: keys are self-verifying, so any chain or network
can carry them, including a custom chain.

![One public walk: the pathfinder publishes Q_n, Q'_n ahead of time, the evaluator reaches sk_n only after n epochs, and a ciphertext sent today opens when sk_n appears.](docs/epoch-chain.svg)

## Basis
- Isogeny VDF: De Feo, Masson, Petit, Sanso (ASIACRYPT 2019)
- Delay Encryption: Burdges, De Feo (EUROCRYPT 2021)
- Ceremony: Basso et al., "Supersingular Curves You Can Trust" (EUROCRYPT 2023)
- Periodic checkpoints of one walk are suggested in DMPS19 (§5.3) as a way to make
  the VDF incremental. Deriving a per-epoch *encryption* key from each checkpoint is
  NOT from these papers and is unreviewed.
- Delay Encryption has not yet been checked against this design. Open: whether its
  Extract has the same key ambiguity as below, and whether it already releases
  intermediate keys along one walk.

## Setup
- `E_0`: supersingular curve over F_p with unknown endomorphism ring (ceremony, 1-of-N honest).
- `N`: prime, `N | p+1`. Pairings `e_i` on `E_i[N]`, groups as in DMPS19.
- Public walk: `φ_i : E_{i-1} → E_i`, each a chain of `T` 2-isogenies.
  `Φ_n = φ_n ∘ … ∘ φ_1`, degree `d_n = 2^(nT)`.
- `Q, Q' ∈ E_0[N]` fixed at setup, spanning `E_0[N]` (so `e_0(Q, Q') ≠ 1`). Pathfinder
  publishes `Q_n = Φ_n(Q)` and `Q'_n = Φ_n(Q')` for `n ≤ horizon`. Both are needed:
  one alone leaves verification satisfied by a coset of size `N`.
- `P = HashToCurve(seed)`, `seed = H(beacon_1 ‖ … ‖ beacon_k)` from public randomness
  published AFTER setup (e.g. Bitcoin block hash, Ethereum block, drand round), so
  nobody could carry `P` along the walk early.
- `g = e_0(P, Q)`, `g' = e_0(P, Q')`.

## Keys
- Public, epoch n: `(E_n, Q_n, Q'_n)` plus globals `(P, Q, Q', g, g', N, T)`.
- Private: `sk_0 = P`, `sk_n = φ_n(sk_{n-1}) = Φ_n(P)`.
- Verify: `sk_n ∈ E_n[N]`, `e_n(sk_n, Q_n) == g^(d_n mod N)` and
  `e_n(sk_n, Q'_n) == g'^(d_n mod N)`.
  Both equations are required. The Weil pairing is alternating, so `e_n(Q_n, Q_n) = 1`
  and the first equation alone is satisfied by every member of `sk_n + ⟨Q_n⟩`, all `N`
  of them. They all decrypt correctly, so the KEM does not notice, but they make
  `H(sk_n)` grindable and unusable as chain randomness.
- Coordinates must be canonical, in `[0, p)`. The arithmetic reduces mod `p`, so
  `sk_n` with `y + k·p` would otherwise pass both equations and hash differently.

## Encrypt to epoch n (KEM + AEAD)
1. `r ←$ Z_N`
2. `C1 = r·Q_n`
3. `K = KDF(g^(r·d_n) ‖ C1 ‖ n)`
4. `C2 = AEAD_K(msg)`; output `(n, C1, C2)`

## Decrypt
`K = KDF(e_n(sk_n, C1) ‖ C1 ‖ n)`
Correctness: `e_n(Φ(P), Φ(rQ)) = e_0(P, rQ)^(deg Φ)`.

## Interfaces
- Beacon: supplies `seed` once.
- Board: publishes `(n, sk_n)`; untrusted, clients verify. Website, IPFS, gossip or any chain.
- Adapter (optional, per existing chain): contract that accepts verified `sk_n`.
- Native chain (optional): block n must carry a valid `sk_n`.
  - Walk = clock; `H(sk_n)` = randomness for producer selection.
  - Transaction ordering by a proof-of-stake validator set.
  - Mempool transactions may be encrypted to block n+1.
  - Bridges/adapters relay `sk_n` to other chains.

## Assumptions
- Isogeny evaluation is sequential (no parallel speed-up).
- Nobody knows End(E_0).
- Pairing/DLP hardness in F_p² (p roughly 1500 bits per DMPS19; verify).
- Classical security only (the pairing breaks under Shor). DMPS19 calls its `F_p2`
  VDF "quantum annoying" because the attack can only begin once the input point is
  known; that does not carry over here, since `P` is fixed at the beacon and public
  for the life of the system, so a quantum adversary may start immediately.

## Known trust points and limits
1. Ceremony: all participants colluding can open early.
2. `Q_n` can't be checked before epoch n without redoing the walk. A wrong `Q_n`
   makes that epoch unopenable, not early-openable. Mitigation: several independent
   pathfinders must agree.
3. Horizon is bounded by catching up, not by a head start: the walk's curves do not
   depend on `P`, so the pathfinder can run arbitrarily far ahead without gaining
   anything early, but a node joining at epoch n must walk `nT` steps unless it
   trusts published checkpoints of the walk state.
4. Faster secret hardware gets keys early by its speed ratio. This is the primary
   parameter constraint, not a secondary one: holding `sk_{n-1}` puts anyone exactly
   `T` steps from `sk_n`, whatever `n` is, so the margin of an epoch is one epoch of
   sequential work and never more.
5. Everything opens to everyone at epoch n; no revocation.
6. Native chain: validators cannot open early, but can delay or censor ordering.
7. The encryptor can always decrypt: the sender knows `r`, hence `K`. For sealed
   bids or commit-and-reveal, `r` must be destroyed, and nobody else can verify that.

## Design notes
- Publishing `sk_1 … sk_{n-1}` leaks nothing about `sk_n`. Unlike the SIDH
  torsion-point attacks there is no secret isogeny: everything is public, and the
  only thing an adversary lacks is elapsed time.
- The walk is derived from a public label rather than published as an evaluation
  key, as DMPS19 does. That removes the evaluation key, its validation and the
  `O(T)` storage. The cost is that every evaluator recomputes the walk: about 1.65x
  in throughput, inferred from DMPS19 Table 3 (0.35 isog/ms to compute the walk,
  0.23 isog/ms to push a point through it), and absorbed by raising `T`.
- The walk rule must step in blocks: hash to a point of order `2^n` on `E_i` and
  take the `n` steps it determines. Hashing per 2-isogeny forces `O(T log p)`
  instead of `O(T log n)` (DMPS19 §7.1), about 150x at 128-bit parameters, while an
  adversary who stores the walk keeps the fast path.
- Cycles in the graph are not a constraint: the total walk over the horizon must
  stay below `√p`, about `2^753` steps for a 1506-bit `p`.
- If the walk is published instead, the compressed form costs about 0.91 bytes per
  step (DMPS19 §7.1): one year at 230 isog/s is `7.3 × 10^9` steps, about 6.6 GB.
  A faster evaluator needs a larger `T` for the same epoch, so this is a floor.



## Toy prototype

`tle/` implements the scheme above at insecure toy parameters, to check that the
chaining and the pairing identity actually hold. Pure Python, standard library
only.

- `tle/field.py` — F_p2 = F_p(i) for p = 3 mod 4, including square roots.
- `tle/curve.py` — points on y^2 = x^3 + x, which is supersingular for p = 3 mod 4,
  so `#E(F_p2) = (p+1)^2` and `E[N]` is rational for every `N | p+1`.
- `tle/isogeny.py` — 2-isogenies by Velu, and the public walk as a resumable state.
- `tle/pairing.py` — the Weil pairing by Miller's algorithm.
- `tle/scheme.py` — setup, the epoch keys, verification, encrypt and decrypt.
- `tools/search_params.py` — finds toy primes `p = 2^a * N * f - 1`.
- `tools/demo.py` — pathfinder, encryption to a future epoch, then the evaluator.

```sh
python3 -m unittest discover -s tests
python3 tools/demo.py --epochs 4 --target 3
```

Default toy parameters: `p = 2^16 * 134217893 - 1` (44 bits), `N = 134217893`.

### What the prototype establishes

- Velu's 2-isogeny is a group homomorphism onto the stated codomain, and the dual
  step composes with it to an isomorphism times `[2]`.
- The Weil pairing is bilinear and non-degenerate on `E[N]`.
- **`e_n(Phi_n(P), Phi_n(Q)) = e_0(P, Q)^(2^(nT))`** holds step by step along the
  walk. This is the identity the whole design rests on, and it is what makes
  `sk_n` verifiable against `(E_n, Q_n)` without redoing the walk.
- An epoch key verifies for its own epoch and for no other.
- Encrypt to epoch `n`, walk to epoch `n`, decrypt: the message comes back.

### What it does not establish

- **Nothing about security.** 44 bits of `p` is breakable by hand. The claim
  tested is correctness of the chaining, not hardness.
- **Nothing about the delay.** Each step here spends most of its time sampling
  points to find the 2-torsion, which a real implementation gets from a
  precomputed `2^(nT)`-torsion basis. Step cost is not indicative.
- `E_0` is `y^2 = x^3 + x`, whose endomorphism ring is *known*. The real scheme
  needs the ceremony of Basso et al.; trust point 1 above is wide open here.
- The symmetric layer is SHAKE256 as a stream cipher with an HMAC-SHA256 tag,
  because the standard library has no AEAD. It is a stand-in, not the AEAD the
  design specifies.
- Backtracking is avoided by excluding the dual kernel, but the walk is not
  otherwise constrained, so it can still ride short cycles in the 2-isogeny graph.
  At real parameters this is harmless: the total walk must stay under `sqrt(p)`,
  about `2^753` steps for a 1506-bit `p`.
- The walk steps one 2-isogeny at a time, hashing at each step to pick the kernel.
  A real implementation must step in blocks driven by a point of order `2^n`, or it
  pays `O(T log p)` instead of `O(T log n)` to compute the walk — about 150x at
  128-bit parameters. See Design notes above.

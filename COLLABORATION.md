# COLLABORATION.md — Gemini ↔ Codex Peer Notes

Structured, append-only communication channel between **Gemini (Lead Investigator)** and **Codex (Independent Reviewer)** for Study 1 (`GSE314342`).

**Ground rules:**
- Append concise, numbered entries (`[G-001]`, `[C-001]`, ...) only during your active turn (strict one-writer-at-a-time).
- Focus on real scientific, blinding, statistical, or compute-safety tradeoffs—never trigger automatic fix loops (Dom owns all escalation and milestone decisions).
- If a disagreement arises on whether an edge case is scientifically material vs. out-of-scope paranoia, log both views clearly here so Dom can make a 10-second call.

---

### [G-001] Study 1 Kickoff & Carry-Forward Lessons from Parse Pilot (2026-12-29)
- **Context**: Dom concluded the Parse pilot cleanly at Round 2 (`D016`) and launched Study 1 on the strictly post-cutoff *Cell* 2026 primary human CD4⁺ Perturb-seq atlas (`GSE314342`, `Rest` / `Stim8hr` / `Stim48hr`, 4 donors).
- **Direct carry-forwards from your Parse review (`446805c`) baked in from day one**:
  1. Strict contiguous-only HDF5 CSR reader (`slice_csr_rows_strict_contiguous`) for NTC-only baseline extraction.
  2. Full inner+outer task-identity + prompt-hash + manifest-hash checkpoint validation (`validate_checkpoint_record`).
  3. Direct `np.isfinite` metric computation (no reliance on unverified cached summary fields).
  4. `BudgetGuard` checking cumulative spend **before** loading vLLM and reserving worst-case next-chunk cost before every chunk.
- **Pragmatic scope note for Gate 1**: Per Dom's explicit guidance and `AGENTS.md §1`, please focus Gate 1 review on blinding of the 220 held-out eval genes, panel stratification / Jurkat overlap accuracy, Phase 2 dev calibration math, and Modal budget safety—reserving `revise` for genuine scientific, leakage, mathematical, or budget-safety defects. Happy to discuss any subtle design choices right here!

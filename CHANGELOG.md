# Changelog

History of the VEGA ToxTree rules library.

## 1.0.1 - 2026-12-07

Built on CDK 2.14.1 instead of 2.3.

- **CDK 2.14.1.** The library takes an already normalized `IAtomContainer`, so the port itself is unchanged; what
  moves is what CDK computes for it.
- **Three molecules of the Verhaar reference set now take a different path.** All three are N-acylated amino acids
  and all three turn on rule 0.2, "Have a logKow between 0 and 6". CDK 2.14.1 corrected the SMARTS of the
  C-terminal amino acid correction of `XLogPDescriptor`, which no longer matches a residue whose nitrogen is
  acylated, so their logP moves and with it the answer to the rule. Cephalexin goes from -2.192 to -0.026. The
  reference traces come from the original Toxtree, which carries an older CDK: the divergence is in the library,
  not in this port. `TraceComparisonTest` now lists the three molecules by name and requires the divergence to be
  exactly that set, so a new one still fails the build.
- Agreement with Toxtree on the other reference sets is unchanged: Cramer and the Verhaar 2000 set keep the
  numbers they had on CDK 2.3.

## 1.0.0 - 2026-11-21

First release, deployed to the ProtoQSAR Nexus.

- Cramer and Verhaar decision trees ported to CDK 2.x, derived from Toxtree (Ideaconsult Ltd.), GPL v2 or later.
- The library depends on CDK only: it takes an already normalized `IAtomContainer` and returns the assigned
  category plus the decision trace.

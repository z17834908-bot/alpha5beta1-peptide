# Target intake report

The target intake tool writes one report per input package with these sections:

1. Input status and coordinate source, format, SHA256, model count, method, and resolution.
2. FASTA accession, header, parsed species, sequence length, sequence hash, and ambiguous/nonstandard symbols.
3. Every structure chain with label/auth chain IDs, entity description, molecule class, role assignment, sequence match, and observed residue count.
4. Reference-to-construct residue mapping, including author numbering, insertion codes, missing coordinates, substitutions, and residues outside the construct.
5. Explicit single-chain generator subunit/region selection, or an empty selection awaiting evidence.
6. Backend-specific length check, or an explicit unchecked state; the intake never truncates a sequence.
7. Interface constraint count. The table stays empty until a sourced constraint is supplied.
8. Public-reference context and the boundary between a method example and an approved research target.

Public sequences and structures default to `input_status: unconfirmed`. The report must not describe a reference chain as the formally selected project construct unless the research team records that decision.

# Explicit quadratic Frobenius non-Koszul example

Status: proof_written; independent mathematical audit pending. Two exact computational methods agree, which is not an external or independent mathematical audit.

The original source is Bhatoy–Ingalls–LaRoche–Nookala, arXiv:2511.08390v1, p11, Question2.12. The question asks whether a graded associative Frobenius algebra with Hilbert series (1+t)^4 can be non-Koszul. The explicit ten-relation algebra meets that requirement, and is additionally quadratic and graded symmetric.

Verifier86 specifies the six dual relations and ten Frobenius-side relations separately, checks orthogonality and dimensions, and uses full original word-space relation matrices. It does not use the earlier incremental Hilbert helper. The sixteen basis words and all trace pairings are explicit; each nontrivial complementary pairing has determinant -1. Degree5 of E vanishes, hence all higher degrees vanish.

The full degree5 relation matrix of E! has rank966 in1024 columns. A separate normalized bar-complex construction from the multiplication table has differential ranks0,56,568,966 and checks d*d=0. It gives Tor_4,5 dimension2 directly.

On 2026-10-25 a targeted web search for the question, the authors with “counterexample”, “non-Koszul 1,4,6,4,1”, and Frobenius Hilbert series (1+t)^4 found the original question but no verified later answer. This is a limited search, not a priority claim. The arXiv abstract page listed only v1; its exact reference is https://arxiv.org/abs/2511.08390v1 . No external messages or publication were made.

Question2.13 and the global AS4 classification remain unresolved.

The final verifier also extracts two explicit bar-cycle representatives (102 and106 terms), checks that their boundaries vanish, and verifies independence modulo the image of d5 by exact elimination. They are stored in the certificate; the full rerun passes.

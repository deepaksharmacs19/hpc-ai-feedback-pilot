# Execution Feedback and AI-Optimized Matrix Multiplication

Author: Deepak Sharma, Independent Researcher  
Status: Exploratory pilot. This study is not peer reviewed.

## Research question

How does correctness and timing feedback affect an AI assistant's revision of a CPU matrix multiplication program? In three comparisons, the numerical tests passed for all six final programs. Results were mixed: the feedback version had a lower median in one comparison, and the no-feedback version had a lower median in two. This is not evidence of a general or causal effect of feedback.

## Contents

- `HPC_Pilot_Full_Report.pdf`: report, chat links, and additional details including timing ranges.
- `records/`: original uploaded C sources, measurements, metadata, and test scripts. `CD`, `EF`, and `GH` identify the later comparisons. The earlier A/B pilot is retained for transparency.
- `reconstructed/`: C1, E1 and G1 C source extracted from the first response in each corresponding shared chat snapshot. These files were not in the original uploaded ZIP. They were syntax-checked but their bytes cannot be verified against any original saved files.
- `transcripts/`: text extracted from the shared Claude chat snapshots and an index of their URLs. Extractions may be incomplete and links can be revoked. Check shared material for personal information before publishing.
- `timing_ranges.csv`: min, max and median from the 11 recorded rounds for each program and size in each comparison.

## System and limitations

The CPU was a 12th Gen Intel Core i7-1255U, as reported by the researcher. The evaluation used GCC 16.2.0 on Windows 11 with -O2 -std=c11 -shared. There was one matrix multiplication kernel, three generated outputs per condition, and one randomly generated input pair at each evaluation size per comparison. Earlier C/D revision prompts differed; later E/F and G/H used a shared core revision request with feedback added in the feedback condition. The exact model identifier and hidden chat context were not independently verified.

The F2, G2 and H2 sources contain undefined pointer arithmetic for some columns when the matrix has exactly N*N elements. Passing numerical tests does not establish valid C behavior. The files are kept unchanged as experimental records, not recommended production implementations. Corrected variants must be separate and re-evaluated.

## Reproduction notes

The scripts require Python 3 and GCC. The recorded results and metadata are historical data. The evaluation scripts generate new random seeds and write to fixed filenames; rerunning them may overwrite data. Run on a separate copy. File names were used on Windows, a case-insensitive filesystem; for Linux, compare each script's source paths with the actual filenames and adjust a separate copy as needed. A rebuilt run on different hardware or an altered environment is not expected to reproduce identical timings. Examine generated native code before executing it.

The 11 timing rounds per program are repeated timings, not independent AI generations. CPU scheduling and frequency were not controlled. The numerical reference is not exhaustive and does not verify bitwise equality or all C behavior.

## Sharing

No public repository or DOI has been assigned. Verify that you can share the prompts, Claude output and public links, and check their content and relevant venue policies before publication. The code and records retain their original provenance; a license has not been selected. AI tools assisted research planning, scripts, analysis and drafting; Claude produced the generated code.

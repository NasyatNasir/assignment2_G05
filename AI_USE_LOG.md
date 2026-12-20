# AI USE LOG
 
<!-- SECB3203 prompt log. Policy: PROPOSED - for approval by the SECB3203 course team before circulation to students. Fill in, then run: python tools/check_ai_log.py AI_USE_LOG.md --assessment <key> -->
 
- Course: SECB3203
- Assessment: Assignment 2 (Expression Analysis Toolkit)
- Student name: Muhammad Nasyat bin Mohamad Nasir
- Matric no: A24CS0141
- Group ID: G05
- AI level: 2
- Tools cited: Anthropic (2026). Claude (Claude Sonnet 5.5). Retrieved 19 December 2026 from https://claude.ai
 
## Declaration (tick exactly one)
 
- [ ] NIL RETURN: I did not use any generative AI tool for this assessment.
- [x] I used AI. Every interaction that influenced my work is logged below. The log is true and complete.
 
## Entry 1
 
- Date: 19 December 2026, 14:20
- Tool: Anthropic (2026). Claude (Claude Sonnet 5.5). Retrieved 19 December 2026 from https://claude.ai
- Purpose: explain
- Prompt: "self class?", "what is self here?", "what this class have?", "_scale return?", "cpm use which data?", "_rebuild?"
- Output: Plain-language explanations of self, the ExpressionDataset class, the scale label, which data cpm() uses, and what the given _rebuild helper does.
- Verified by: compared with the assignment brief and the starter code
- My change: Used the explanations to understand the class; no code copied.
- Used in: not used
 
## Entry 2
 
- Date: 19 December 2026, 14:33
- Tool: Anthropic (2026). Claude (Claude Sonnet 5.5). Retrieved 19 December 2026 from https://claude.ai
- Purpose: debug
- Prompt: "this is correct?" followed by my zscore() code (pasted several times as I fixed it)
- Output: Said the scale check was backwards (!= should be ==) and that the method must return a dataset through _rebuild.
- Verified by: ran pytest on a raw dataset
- My change: Changed the condition to == 'zscore'. Kept my own per-gene mean/std and the zero-variance handling.
- Used in: src/a2_expression.py, ExpressionDataset.zscore
 
## Entry 3
 
- Date: 19 December 2026, 14:48
- Tool: Anthropic (2026). Claude (Claude Sonnet 5.5). Retrieved 19 December 2026 from https://claude.ai
- Purpose: debug
- Prompt: my log2() code
- Output: Said the scale check should refuse anything except raw or cpm, and that pseudocount <= 0 must raise.
- Verified by: ran the pseudocount=0 test
- My change: Fixed the scale check and changed the pseudocount check to <= 0.
- Used in: src/a2_expression.py, ExpressionDataset.log2
 
## Entry 4
 
- Date: 19 December 2026, 15:01
- Tool: Anthropic (2026). Claude (Claude Sonnet 5.5). Retrieved 19 December 2026 from https://claude.ai
- Purpose: debug
- Prompt: my cpm() code
- Output: Pointed out that the zero-total check needs .any(), not .all() or a plain ==, and that the helper is called _rebuild.
- Verified by: hand check with counts 30/70 and 5/15
- My change: Changed .all() to .any(). Fixed self.rebuild to self._rebuild.
- Used in: src/a2_expression.py, ExpressionDataset.cpm
 
## Entry 5
 
- Date: 19 December 2026, 15:11
- Tool: Anthropic (2026). Claude (Claude Sonnet 5.5). Retrieved 19 December 2026 from https://claude.ai
- Purpose: hint, generate-code
- Prompt: "don't give me a code just tell me how should i do filter_genes", later "can you shows me the code for this part?"
- Output: A step-by-step plan, then three lines that pick the kept gene names and build the smaller dataset.
- Verified by: ran a test on a small table
- My change: I wrote the CPM comparison, the pass count and the checks myself. I fixed len(self) and the "not keep.any()" check after feedback. I used the three AI lines for the final return.
- Used in: src/a2_expression.py, ExpressionDataset.filter_genes
 
## Entry 6
 
- Date: 19 December 2026, 15:25
- Tool: Anthropic (2026). Claude (Claude Sonnet 5.5). Retrieved 19 December 2026 from https://claude.ai
- Purpose: hint, generate-code, debug
- Prompt: "counts_to_dataset what this?", "just flip it?", "what the function for transpose?", "how to add?", "how to do these?" and my code
- Output: Explained transposing, reset_index, the condition list and the two ValueError checks, with short code snippets.
- Verified by: ran test_counts_to_dataset
- My change: Assembled the function myself. Fixed the missing reset_index and the condition list after feedback. Used the AI check lines for the gene column and the gene_ prefix.
- Used in: src/a2_expression.py, counts_to_dataset
 
## Entry 7
 
- Date: 19 December 2026, 16:02
- Tool: Anthropic (2026). Claude (Claude Sonnet 5.5). Retrieved 19 December 2026 from https://claude.ai
- Purpose: tests-plan, debug
- Prompt: "in the assignment is there any minimum tests said?", "for cpm table must be in dataframe?", my test code, and the pytest error output
- Output: A test plan and fixes for my tests (matrix() needs brackets, the misspelled pseudocount argument, the missing sample columns). One AI suggestion was wrong: pytest.approx does not accept a nested list.
- Verified by: ran python -m pytest
- My change: Replaced the nested pytest.approx with np.testing.assert_allclose. Fixed my other test mistakes.
- Used in: tests/test_a2_expression.py (test_cpm, test_counts_to_dataset, test_log2_zero_pseudocount)
 
 
<!-- Copy the whole 'Entry' block for each extra interaction: ## Entry 9, ## Entry 10 ... -->
 
# AI USE LOG (MEMBER 2)
 
<!-- SECB3203 prompt log. Policy: PROPOSED - for approval by the SECB3203 course team before circulation to students. Fill in, then run: python tools/check_ai_log.py AI_USE_LOG.md --assessment <key> -->
 
- Course: SECB3203
- Assessment: Assignment 2 (Expression Analysis Toolkit)
- Student name: Mohamad Asyik Illahi bin Nasruddin
- Matric no: A24CS0113
- Group ID: G05
- AI level: 2
- Tools cited: Anthropic (2026). Claude (Claude Sonnet 5.5). Retrieved 20 December 2026 from https://claude.ai
 
## Declaration (tick exactly one)
 
- [ ] NIL RETURN: I did not use any generative AI tool for this assessment.
- [x] I used AI. Every interaction that influenced my work is logged below. The log is true and complete.
 
## Entry 1
 
- Date: 20 December 2026
- Tool: Anthropic (2026). Claude (Claude Sonnet 5.5). Retrieved 20 December 2026 from https://claude.ai
- Purpose: generate-code, tests-plan, explain, generate-text
- Prompt: "help me divide task for 4 members", "make task division equally", "give me code for task 2", "how to test it", "how to commit it to github", then I pasted the GROUP_CONTRACT.md and README.md templates and asked "help me finish this".
- Output: A task split for 4 members; code for ExpressionDataset __init__, from_raw, properties, __len__, __repr__, matrix, gene_columns, with_metadata and group_summary; two pytest tests; setup, pytest and Git commands; and draft text for GROUP_CONTRACT.md and README.md.
- Verified by: read the code against the assignment brief and ran python -m pytest tests/test_a2_expression.py and ruff check src.
- My change: Pasted the code into my branch (Task_2) after reading each method, wrote my own commit messages, and edited the contract and README text to match our group's real names, roles and contributions. I did not use any AI code for the other members' methods.
- Used in: src/a2_expression.py (gene_columns, __init__, from_raw, table/samples/genes/scale/cleaning_log properties, __len__, __repr__, matrix, with_metadata, group_summary), tests/test_a2_expression.py, GROUP_CONTRACT.md, README.md.
 
# AI USE LOG (MEMBER 3)
 
<!-- SECB3203 prompt log. Policy: PROPOSED - for approval by the SECB3203 course team before circulation to students. Fill in, then run: python tools/check_ai_log.py AI_USE_LOG.md --assessment <key> -->
 
- Course: SECB3203
- Assessment: Assignment 2 (Expression Analysis Toolkit)
- Student name: Yaaswiny Abbiramavally Thinaharan
- Matric no: A24CS0213
- Group ID: G05
- AI level: 2
- Tools cited: OpenAI (2026). ChatGPT (GPT-5). Retrieved 12 October 2026 from https://chat.openai.com
 
## Declaration (tick exactly one)
 
- [ ] NIL RETURN: I did not use any generative AI tool for this assessment.
- [X] I used AI. Every interaction that influenced my work is logged below. The log is true and complete.
 
## Entry 1

- Date: 2026-12-20 (evening, local)
- Tool: Gemini (web interface, accessed 2026-12-20, https://gemini.google.com/?utm_source=ai_use_log&utm_medium=assignment&utm_campaign=a2_g05)
- Purpose: explain
- Prompt: Could you guide me on Task 3 normalization and filtering (`cpm`, `log2`, `zscore`, `filter_genes`, `counts_to_dataset`) and give hints on keeping ExpressionDataset immutable?
- Output: Provided guidance and NumPy/pandas patterns for per-sample CPM scaling, `log2` with pseudocount, per-gene `zscore`, CPM-based gene filtering, and returning new ExpressionDataset copies without mutating input tables.
- Verified by: Ran python -m pytest tests/test_a2_expression.py and python -m ruff check src (blocked at runtime by missing `matrix()` starter method; noted W293 and B905 lint items).
- My change: Adopted the immutable return pattern and added unit tests in tests/test_a2_expression.py; still need to clean up W293 and B905 and verify once matrix() is restored.
- Used in: src/a2_expression.py (cpm, log2, zscore, filter_genes, counts_to_dataset) and tests/test_a2_expression.py.

## Entry 2

- Date: 2026-12-20 (evening, local)
- Tool: Gemini (web interface, accessed 2026-12-20, https://gemini.google.com/?utm_source=ai_use_log&utm_medium=assignment&utm_campaign=a2_g05)
- Purpose: explain
- Prompt: Could you teach me how to implement Task 4 Welch t-statistic ranking (`rank_genes`) with NumPy and give hints for a hand-checked test?
- Output: Explained the `log2_fold_change` and Welch `t_stat` (`ddof=1`) formulas, tie-breaking by gene name, validation errors, and a hand-checked 2-vs-2 sample calculation.
- Verified by: Checked the arithmetic by hand and ran `python -m pytest tests/test_a2_expression.py` (blocked by missing `matrix()` on the current branch).
- My change: Implemented `rank_genes` using boolean masks and `np.log2`/`np.sqrt` without SciPy, and added hand-checked and tie/error tests in `tests/test_a2_expression.py`.
- Used in: `src/a2_expression.py` (`ExpressionDataset.rank_genes`) and `tests/test_a2_expression.py`.

## Entry 3

- Date: 2026-12-20 (evening, local)
- Tool: Gemini (web interface, accessed 2026-12-20, https://gemini.google.com/?utm_source=ai_use_log&utm_medium=assignment&utm_campaign=a2_g05)
- Purpose: explain
- Prompt: Could you guide me on Task 5 CSV export (`to_csv` and `export_ranking`) and give hints on parent directories and rounding?
- Output: Gave `Path.mkdir(parents=True, exist_ok=True)` and copy-before-round export helpers that write CSVs without an index column and return the output `Path`.
- Verified by: Ran `python -m pytest tests/test_a2_expression.py` (`test_to_csv_and_export_ranking_create_dirs_and_no_index` passed).
- My change: Implemented `to_csv` and export_ranking and kept the export test in `tests/test_a2_expression.py`.
- Used in: src/a2_expression.py (`ExpressionDataset.to_csv`, `export_ranking`) and `tests/test_a2_expression.py`.

## Entry 4

- Date: 2026-12-20 (evening, local)
- Tool: Gemini (web interface, accessed 2026-12-20, https://gemini.google.com/?utm_source=ai_use_log&utm_medium=assignment&utm_campaign=a2_g05)
- Purpose: explain
- Prompt: Could you teach me how to draft Task 6 (`docs/interpretation.md`) and give hints for Sections 1 to 6 in Markdown?
- Output: Provided a Markdown draft covering conceptual answers for Sections 1, 3, 4, 5, and 6 plus placeholders for pipeline outputs in Sections 1–3.
- Verified by: Compared against the `docs/interpretation.md` prompt instructions and flagged data-dependent sections to fill only after `main()` runs.
- My change: Kept the conceptual text in Markdown format and left `[TODO]` markers where `results/` and `params.json` values are still pending T1 and `matrix()` integration.
- Used in: `docs/interpretation.md` (Sections 1–6).

 
<!-- Copy the whole 'Entry' block for each extra interaction: ## Entry 2, ## Entry 3 ... -->
 
# AI USE LOG (MEMBER 4)
 
<!-- SECB3203 prompt log. Policy: PROPOSED - for approval by the SECB3203 course team before circulation to students. Fill in, then run: python tools/check_ai_log.py AI_USE_LOG.md --assessment <key> -->
 
- Course: SECB3203
- Assessment: Assignment 2 (Expression Analysis Toolkit)
- Student name: BAI HAOXIN
- Matric no: X26EC0003
- Group ID: G05
- AI level: 2
- Tools cited: OpenAI (2026). ChatGPT. Retrieved 20 December 2026 from https://chatgpt.com
 
## Declaration (tick exactly one)
 
- [ ] NIL RETURN: I did not use any generative AI tool for this assessment.
- [x] I used AI. Every interaction that influenced my work is logged below. The log is true and complete.
 
## Entry 1
 
- Date: 20 December 2026
- Tool: OpenAI ChatGPT, accessed 20 December 2026, https://chatgpt.com
- Purpose: Ensure that the code is correct
- Prompt: TO briefly summarize the part i am responsible for the assigment,what do i need to do?
- Output: Suggested implementations for gene_columns, clean_expression, to_csv and export_ranking, together with explanations of the five cleaning rules.
- Verified by: Compared the suggested code with the assignment requirements and the original Python template.
- My change: I selected the functions related to my assigned tasks and added them to the existing Python file.
- Used in: src/a2_expression.py
 
<!-- Copy the whole 'Entry' block for each extra interaction: ## Entry 2, ## Entry 3 ... -->
 

 ## Group signatures

- Signed: MUHAMMAD NASYAT BIN MOHAMAD NASIR, A24CS0141, 20/12/2026
- Signed: MOHAMAD ASYIK ILLAHI BIN NASRUDDIN, 20/12/2026
- Signed: YAASWINY ABBIRAMAVALLY THINAHARAN, 20/12/2026
- Signed: BAI HAOXIN, 20/12/2026
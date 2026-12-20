# AI USE LOG

<!-- SECB3203 prompt log. Policy: PROPOSED - for approval by the SECB3203 course team before circulation to students. Fill in, then run: python tools/check_ai_log.py AI_USE_LOG.md --assessment <key> -->

- Course: SECB3203
- Assessment: Assignment 2 (Expression Analysis Toolkit)
- Student name: Muhammad Nasyat bin Mohamad Nasir; <other members' full names>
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
- Assessment: <e.g. Lab 4>
- Student name: <full name>
- Matric no: <matric>
- Group ID: <group work only, else n/a>
- AI level: <0, 1 or 2 - see the assessment brief>
- Tools cited: <UTM format, e.g. OpenAI (2026). ChatGPT (GPT-5). Retrieved 12 October 2026 from https://chat.openai.com>

## Declaration (tick exactly one)

- [ ] NIL RETURN: I did not use any generative AI tool for this assessment.
- [ ] I used AI. Every interaction that influenced my work is logged below. The log is true and complete.

## Entry 1

- Date: <Date and time of the interaction>
- Tool: <Tool name, version, access date and URL (UTM citation format)>
- Purpose: <One of: explain, hint, review, debug, generate-code, generate-text, tests-plan, other>
- Prompt: <The exact prompt you typed (paste it)>
- Output: <What the AI gave back, in 1 to 3 lines (attach the full text if you used it)>
- Verified by: <How you checked it: ran pytest, read the docs, compared with data, asked lecturer>
- My change: <What you accepted, rejected or rewrote, and why>
- Used in: <File and function, or report section, where it ended up (or 'not used')>

<!-- Copy the whole 'Entry' block for each extra interaction: ## Entry 2, ## Entry 3 ... -->

# AI USE LOG (MEMBER 4)

<!-- SECB3203 prompt log. Policy: PROPOSED - for approval by the SECB3203 course team before circulation to students. Fill in, then run: python tools/check_ai_log.py AI_USE_LOG.md --assessment <key> -->

- Course: SECB3203
- Assessment: <e.g. Lab 4>
- Student name: <full name>
- Matric no: <matric>
- Group ID: <group work only, else n/a>
- AI level: <0, 1 or 2 - see the assessment brief>
- Tools cited: <UTM format, e.g. OpenAI (2026). ChatGPT (GPT-5). Retrieved 12 October 2026 from https://chat.openai.com>

## Declaration (tick exactly one)

- [ ] NIL RETURN: I did not use any generative AI tool for this assessment.
- [ ] I used AI. Every interaction that influenced my work is logged below. The log is true and complete.

## Entry 1

- Date: <Date and time of the interaction>
- Tool: <Tool name, version, access date and URL (UTM citation format)>
- Purpose: <One of: explain, hint, review, debug, generate-code, generate-text, tests-plan, other>
- Prompt: <The exact prompt you typed (paste it)>
- Output: <What the AI gave back, in 1 to 3 lines (attach the full text if you used it)>
- Verified by: <How you checked it: ran pytest, read the docs, compared with data, asked lecturer>
- My change: <What you accepted, rejected or rewrote, and why>
- Used in: <File and function, or report section, where it ended up (or 'not used')>

<!-- Copy the whole 'Entry' block for each extra interaction: ## Entry 2, ## Entry 3 ... -->

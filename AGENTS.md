# Project coding style

Use `run_cluster.py` as the reference for this coursework project.

- Open each working module with a short description and a few lines of pseudocode. Put a working command near the top of a command-line script where it helps.
- Use ordinary assignments, straightforward loops and conditions, and names that explain what values represent. Write functions and classes in the style of the classroom examples, without type annotations.
- Use explicit `for` loops and `if/else` statements in place of comprehensions, generator expressions and inline conditionals.
- Use descriptive names in loops and take the needed items directly when reading a tuple. Avoid the standalone `_` placeholder.
- Keep comments short and in English. Use them to explain why a step is needed or what a file or result means.
- Give important paths and intermediate values their own names. Write simple text tables with `print()` and use Python's CSV tools for tables that need quoting.
- Report input errors in plain language. When a command handles an input error, print the reason and use a bare `return`. Keep the result files focused on information used by the project.
- Keep helpers that are reused or explain a distinct step. Tell the user before changing a core clustering or simulation method.

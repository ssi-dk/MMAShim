Read @README.md for information about this repo.

After making changes to the code:
* Run `ruff check .` and fix lints. If lints fail but they are not trivially fixable, alert the user. Do not compromise code intent to silence a lint.
* Run `uvx ty check` for type checks. Same rule as above - alert the user if fixing the type error would compromise code intent, efficiency or result in large scale changes.
* Run `ruff format .`

If these tools are not available, alert the user and do not attempt to install them.

"""Spreadsheet display safety for human-facing CSV reports."""


def spreadsheet_cell(value):
    """Escape formula-like text while keeping measured numbers numeric."""
    if isinstance(value, str) and (value.lstrip().startswith(("=", "+", "-", "@"))
                                   or value.startswith(("\t", "\r", "\n"))):
        return "'" + value
    return value

"""Read one sheet of an xlsx into a DataFrame (header-less) via openpyxl."""
import openpyxl
import pandas as pd


def read_sheet(path, sheet):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    rows = [list(r) for r in wb[sheet].iter_rows(values_only=True)]
    rows = [r for r in rows if any(c is not None for c in r)]
    width = max(len(r) for r in rows)
    return pd.DataFrame([r + [None] * (width - len(r)) for r in rows])

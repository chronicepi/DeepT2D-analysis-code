MODEL_ORDER = ("DeepT2D", "QDiabetes", "QDiabetesC", "ARIC", "FOS", "CDRS", "NCDRS", "TOPICS6")

def legend_rowwise(handles, ncol):
    # Matplotlib fills down each column. Supply handles so readers see MODEL_ORDER by row.
    return [handles[i] for col in range(ncol) for i in range(col, len(handles), ncol)]

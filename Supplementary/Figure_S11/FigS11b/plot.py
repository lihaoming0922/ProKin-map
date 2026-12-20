from shared.timecourse import render


def plot(tables):
    return render(tables, param="gamma", key="cytoDR", title="Mean cytoplasmic DR")

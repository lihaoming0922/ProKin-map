from shared.timecourse import render


def plot(tables):
    return render(tables, param="beta", key="MRF", title="MRF")

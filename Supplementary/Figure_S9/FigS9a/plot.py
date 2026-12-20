from shared.timecourse import render


def plot(tables):
    return render(tables, param="alpha", key="concentration", title="NEW / 1,000 µm³")

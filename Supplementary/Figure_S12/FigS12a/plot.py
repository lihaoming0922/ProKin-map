from shared.timecourse import render


def plot(tables):
    return render(tables, param="lambda", key="nuclear", title="NEW nuclear fraction")

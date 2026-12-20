import matplotlib.pyplot as plt


def plot(tables):
    tab = tables["baseline"]
    fig, ax = plt.subplots(figsize=(5, 4.2), layout="constrained")
    ax.scatter(tab.relative, tab.MRF, s=38, color="#356987")
    ax.set(xlabel="Relative abundance", ylabel="MRF")
    ax.margins(.18)
    curve = tables["fit"]
    result = tables["pearson"].iloc[0]
    ax.plot(curve.x, curve.y, color="#bf5861")
    ax.fill_between(curve.x, curve.lower, curve.upper, color="#bf5861", alpha=.15)
    ax.set_title(f"Pearson r = {result.r:.3f}, P = {result.p:.3g} (n = {int(result.n)})")
    return fig

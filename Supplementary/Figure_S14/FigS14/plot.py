from shared.embedding import by_feature


def plot(tables):
    return by_feature(tables, "Peripheral fraction", cmap="magma")

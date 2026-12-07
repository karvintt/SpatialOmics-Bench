"""A standalone demonstration of buffered spatial evaluation on synthetic data."""

import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler


def generate_data(rng):
    """Generate toy RNA counts and correlated regional protein intensities."""
    coordinates = np.indices((48, 48)).reshape(2, -1).T
    x, y = coordinates.T
    signal = np.column_stack(
        [np.sin(x / 6), np.cos(y / 7), np.sin((x + y) / 8), np.cos((x - y) / 5)]
    )
    gene_weights = rng.normal(0, 0.35, (4, 60))
    counts = rng.poisson(np.exp(2 + signal @ gene_weights))
    proteins = 8 + signal @ rng.normal(size=(4, 4))
    proteins += rng.normal(0, 0.3, proteins.shape)
    return coordinates, counts, proteins


def buffered_split(coordinates, rng):
    """Hold out whole blocks and exclude nearby rows from training and validation."""
    block_x, block_y = (coordinates // 8).T
    block_ids = 6 * block_x + block_y
    blocks = rng.permutation(np.unique(block_ids))
    training = np.flatnonzero(np.isin(block_ids, blocks[:22]))
    validation = np.flatnonzero(np.isin(block_ids, blocks[22:29]))
    test = np.flatnonzero(np.isin(block_ids, blocks[29:]))

    buffer = 1.5
    validation = validation[cKDTree(coordinates[test]).query(coordinates[validation])[0] > buffer]
    held_out = np.concatenate([validation, test])
    training = training[cKDTree(coordinates[held_out]).query(coordinates[training])[0] > buffer]
    return training, validation, test


def features(counts, training):
    totals = counts.sum(axis=1, keepdims=True)
    normalized = np.log1p(10_000 * counts / np.maximum(totals, 1))
    selected = np.argsort(normalized[training].var(axis=0), kind="stable")[-24:]
    matrix = normalized[:, selected]
    return StandardScaler().fit(matrix[training]).transform(matrix)


def median_spearman(targets, predictions):
    correlations = [
        spearmanr(target, predicted).statistic
        for target, predicted in zip(targets.T, predictions.T)
    ]
    return float(np.nanmedian(correlations))


def main():
    coordinates, counts, proteins = generate_data(np.random.default_rng(2026))
    train, validation, test = buffered_split(coordinates, np.random.default_rng(42))
    matrix = features(counts, train)

    validation_scores = []
    for alpha in (0.1, 1.0, 10.0, 100.0, 1000.0):
        model = Ridge(alpha=alpha).fit(matrix[train], proteins[train])
        score = median_spearman(proteins[validation], model.predict(matrix[validation]))
        validation_scores.append((score, model))
    score, model = max(validation_scores, key=lambda candidate: candidate[0])

    observed = proteins[test]
    prediction = model.predict(matrix[test])
    baseline_mae = np.abs(observed - proteins[train].mean(axis=0)).mean()
    ridge_mae = np.abs(observed - prediction).mean()
    excluded = len(coordinates) - len(train) - len(validation) - len(test)

    print("Synthetic demonstration")
    print(f"Bins: {len(train)} train, {len(validation)} validation, {len(test)} test, {excluded} excluded")
    print(f"Validation-selected alpha: {model.alpha:g} (median Spearman {score:.3f})")
    print(f"Test median Spearman: {median_spearman(observed, prediction):.3f}")
    print(f"Test MAE: {ridge_mae:.3f} (training-mean baseline {baseline_mae:.3f})")


if __name__ == "__main__":
    main()

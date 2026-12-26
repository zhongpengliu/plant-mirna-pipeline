"""01b 同来源对照及 read 并集。阈值只用于把值得复核的区域列出来。"""
import numpy as np

from quality_by_tile import union_counts

MIN_COVERAGE = 500            # 每个 Tile × Cycle
MIN_PEERS = 5                 # 不含被评估 Tile
WATCH_Q, STRONG_Q = 2, 5     # 同一周期，低于其他 Tile 的均值中位数
WATCH_PP, STRONG_PP = 1, 5   # Q≤10 或 N 的比例高于同伴的百分点数


def other_medians(values):
    """对每个元素计算去掉它之后的中位数，并列值也适用。"""
    order = np.argsort(values)
    rank = np.arange(len(order))
    lo, hi = (len(order)-2)//2, (len(order)-1)//2
    result = np.empty(len(order))
    result[order] = (values[order[lo+(rank <= lo)]] + values[order[hi+(rank <= hi)]])/2
    return result


def diagnose(n, q, low, known=True):
    """输入矩阵是同一样本、仪器、Run、Flowcell、Lane 内 Tile × Cycle 的观测值。"""
    eligible = (n >= MIN_COVERAGE) & known
    peers = eligible.sum(axis=0) - eligible.astype(int)
    assessable = eligible & (peers >= MIN_PEERS)
    reference_q = np.full(n.shape, np.nan)
    reference_pct = np.full(n.shape, np.nan)
    pct = 100 * low / np.maximum(n, 1)
    for c in range(n.shape[1]):
        keep = assessable[:, c]
        if keep.any():
            reference_q[keep, c] = other_medians(q[keep, c])
            reference_pct[keep, c] = other_medians(pct[keep, c])
    drop = reference_q-q
    rise = pct-reference_pct
    watch = (drop >= WATCH_Q) | (rise >= WATCH_PP)
    strong = (drop >= STRONG_Q) | (rise >= STRONG_PP)
    normal = assessable & ~watch
    # 背景只来自该周期有足够覆盖、未触发提示的 Tile，按 reads 数加权。
    background_n = (normal*n).sum(axis=0)
    background_low = (normal*low).sum(axis=0)
    background = 100*background_low/np.maximum(background_n, 1)
    background[normal.sum(axis=0) < MIN_PEERS] = np.nan
    return dict(peers=peers, assessable=assessable, watch=watch, strong=strong, normal=normal,
                reference_q=reference_q, reference_pct=reference_pct, drop=drop, rise=rise,
                background=background)


def ranges(indices):
    """把从零开始的索引写成从 1 开始的连续区间。"""
    if len(indices) == 0:
        return "-"
    runs = np.split(indices+1, np.flatnonzero(np.diff(indices) != 1)+1)
    return ",".join(str(r[0]) if len(r) == 1 else f"{r[0]}-{r[-1]}" for r in runs)


def impact(tile_bits, cycles, all_bits, normal, cache):
    """对同一条 read 的多个命中取并集。对照需在相同整组周期均未触发提示。"""
    if not len(cycles):
        return 0, 0, 0.0, 0
    exposed, hits = union_counts(tile_bits, cycles)
    key = tuple(cycles)
    if key not in cache:
        controls = np.flatnonzero(normal[:, cycles].all(axis=1))
        background = None
        if len(controls) >= MIN_PEERS:
            counts = [union_counts(all_bits[i], cycles) for i in controls]
            background = sum(hit for _, hit in counts)/sum(n for n, _ in counts)
        cache[key] = background
    rate = cache[key]
    # 缺乏匹配背景时，单列没有背景的暴露量，不把它们算作净超额。
    if rate is None:
        return exposed, hits, 0.0, exposed
    return exposed, hits, hits-exposed*rate, 0

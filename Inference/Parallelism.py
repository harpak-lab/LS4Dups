import threading
from LocalDirectory import PROCESSORS

def parallel_map(f, x, n = PROCESSORS):
    if n == 1:
        l = []
        for e in x:
            y = f(e)
            l.append(y)
        return l
    def worker(sublist, indices, results):
        for idx, val in zip(indices, sublist):
            results[idx] = f(val)

    length = len(x)
    results = [None] * length
    threads = []
    # Split x into n sublists as evenly as possible
    chunk_size = (length + n - 1) // n  # ceil division
    for i in range(n):
        start = i * chunk_size
        end = min(start + chunk_size, length)
        if start >= end:
            break
        sublist = x[start:end]
        indices = range(start, end)
        t = threading.Thread(target=worker, args=(sublist, indices, results))
        threads.append(t)
        t.start()
    for t in threads:
        t.join()
    return results
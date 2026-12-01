from os.path import exists

def saveCSV(filename, data, append = False):
    headers = [k for k in data.keys()]
    if len(headers) == 0:
        return
    rows = len(data[headers[0]])
    assert all([len(data[h]) == rows for h in headers])
    startingFromEmpty = not exists(filename)
    with open(filename, 'a' if append else 'w') as f:
        if not append or startingFromEmpty:
            f.write(", ".join([str(h) for h in headers]))
        for r in range(rows):
            f.write("\n")
            f.write(", ".join([str(data[h][r]) for h in headers]))
        f.close()

def loadCSV(filename):
    with open(filename, 'r') as f:
        line = f.readline()
        headers = line.split(", ")
        headers = [str.strip(h) for h in headers]
        data = {h:[] for h in headers}
        line = f.readline()
        while line != "":
            values = [float(x) for x in line.split(", ")]
            for h, v in zip(headers, values):
                data[h].append(v)
            line = f.readline()
        f.close()
    return data
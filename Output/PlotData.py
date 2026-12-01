from matplotlib import pyplot as plt
from matplotlib import cm as cm
import numpy as np
from numpy import exp, log, mean, std
import scipy.stats

def plot(xs, ys, filename, xlabel, ylabel, title, highlightSites = [], \
         xErrorBars = None, showEqualityLine = False, showRegressionLine = False, logScale = True, xLog = False, yLog = False, asSvg = False, openFig = False, c = None):
    ax = plt.axes()
    if logScale or xLog:
        ax.set_xscale("log")
    if logScale or yLog:
        ax.set_yscale("log")
    if xErrorBars is not None:
        ax.errorbar(xs, ys, xerr= xErrorBars, fmt='bo')
    else:
        ax.scatter(xs, ys, color = 'mediumvioletred', marker = "o")
    for site, i in zip(highlightSites, range(len(highlightSites))):
        ax.axvline(x=site, color='r', label='hotspot {}'.format(i + 1))
    if showEqualityLine:
        ax.axline(xy1=(min(xs),min(xs)), slope = 1)
    if showRegressionLine:
        x = np.array(xs)
        y = np.array(ys)
        try:
            m, b, r_value, p_value, std_err = scipy.stats.linregress(x, y)
            ax.plot(x, m*x+b, '--k')
            ax.text(min(x) + 3/4 * (max(x) - min(x)), min(y) + 1/4 * (max(y) - min(y)), s = "Slope = %.2f\nInt. = %.2f" % (m, b))
            print("Slope: ")
            print(m)
            print("Intercept: ")
            print(b)
        except ValueError:
            pass
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    if openFig:
        return ax
    else:
        plt.savefig(filename + (".svg" if asSvg else ".pdf"), format = 'svg' if asSvg else 'pdf')
        plt.close()

def plotColoredGrid(xs, ys, zs, x_min, x_max, x_steps, y_min, y_max, y_steps, filename, xlabel, ylabel, zlabel, title, highlightSites = [], logScale = True, eliminateHighOutliers = True, xLog = False, yLog = False): #x_min, x_max, x_steps, y_min, y_max, y_steps,

    if logScale or xLog:
        plt.xscale("log")

    if logScale or yLog:
        plt.yscale("log")

    if logScale:
        grid_x = [exp(log(x_min) + (log(x_max) - log(x_min)) / x_steps * i) for i in range(x_steps+1)]
        grid_y = [exp(log(y_min) + (log(y_max) - log(y_min)) / y_steps * i) for i in range(y_steps+1)]
    else:
        grid_x = [x_min + (x_max - x_min) / x_steps * i for i in range(x_steps+1)]
        grid_y = [y_min + (y_max - y_min) / y_steps * i for i in range(y_steps+1)]
    x_array = [grid_x for i in range(y_steps+1)]
    y_array = [[y for i in range(x_steps+1)] for y in grid_y]
    c_array = []


    for j in range(y_steps):
        y_bottom = grid_y[j]
        y_top = grid_y[j+1]
    
        row_c = []
        for i in range(x_steps):
            x_left = grid_x[i]
            x_right = grid_x[i+1]
            c_entries = []
            for x, y, z in zip(xs, ys, zs):
                if (x_left <= x < x_right or x == x_right == x_max) and (y_bottom <= y < y_top or y == y_top == y_max):
                    if not eliminateHighOutliers or z < mean(zs) + 3 * std(zs):
                        c_entries.append(z)
            c = sum(c_entries) / len(c_entries) if len(c_entries) > 0 else np.nan
            row_c.append(c)
        c_array.append(row_c)
        
    plt.pcolormesh(x_array, y_array, c_array, shading='auto', cmap = 'gray')
    for site, i in zip(highlightSites, range(len(highlightSites))):
        plt.axvline(x=site, color='r', label='hotspot {}'.format(i + 1))
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.title(title)
    plt.colorbar()
    plt.savefig(filename + ".pdf", format = 'pdf')
    plt.close()
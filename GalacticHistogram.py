#/bin/python
#Calculate histogram of galactic latitude ranges, weighted by the time in range
#uoptionally plot histogram
#to test use:  python GalacticHistogram.py data
#HISTORY
#26Dec08 Gil add coordType to log name
#26Dec05 Gil add debugging, latitude durations now consistent with events
#26Jul08 Gil argument changes for initialation and reading
#26May28 Gil add option for event histograms in plot, remove ReadGalactic
#26May25 Gil annotate the plot with telescope and elevation
#26May24 Gil initial version
import sys
import numpy as np
import matplotlib.pyplot as plt
import fullpath

# types for histograms
NONTYPE = 0
ASTTYPE = 1
EVETYPE = 2
HOTTYPE = 3

class LatitudeHistogram:
    def __init__(self, bin_width_deg=4., coordType = "Galactic"):
        self.bin_width = float(bin_width_deg)
        # need edge values to do histograms
        self.edges = np.arange(-90., 90., self.bin_width)
        # output histograms,  centers are x axis, count y
        # centers are middles of histogram bars
        self.nEdges = len( self.edges)
        self.centers = self.edges + (self.bin_width/2.)
#        self.centers = self.centers[0:(self.nEdges-1)]
        # counts corresonding to edge ranges
        # counts can be integers or fractions of a day for spectra
        self.counts = np.zeros(len(self.edges), dtype=float)
        # normals are normalized counts
        self.normals = np.zeros(len(self.edges), dtype=float)
        # xs, ys are samples of events, not yet sorted into centers and counts
        self.xs = []
        self.ys = []
        self.date = ""
        self.dataDir = ""
        self.coord = coordType   # flag Galactic, Super Galactic or Dec.a
        self.telIndex = 0
        self.degree = bin_width_deg
        self.total_time_sec = 0.0

    def add_measurement(self, gal_lat_deg, duration_sec):
        """
        gal_lat_deg : float
            Galactic latitude in degrees.
        duration_sec : float
            Duration of this measurement in seconds.
        """
        idx = np.searchsorted(self.edges, gal_lat_deg, side="right") - 1
        if 0 <= idx < len(self.counts):
            self.counts[idx] += duration_sec
            self.total_time_sec += duration_sec

    def normalized(self):
        """
        Returns histogram normalized by total observing time,
        expressed as fraction of a day.
        """
        # if no data yet, just return zeros
        if self.total_time_sec == 0:
            return np.zeros_like(self.counts)

        seconds_per_day = 86400.0
        return self.counts / seconds_per_day

    def bin_centers(self):
        return 0.5 * (self.edges[:-1] + self.edges[1:])

    def readHistogram( self, dataDir, verbose=False):
        """
        read the histogram of Observation Durations verse Super galactic
        Latitudes instead of counting events, the previous histogram is read.
        The file has this type of format.
#DATE     = 26May29 
#TELINDEX = 1 
#DATADIR  = /media/karl/pi1-data-26May29 
#BINWIDTH =      4.0 / Degrees
#SUPER    = True               < this is added for super galactic coordinates
#Center   Duration 
# (deg)     (min)  
   -88.0     0.00 
   -84.0     0.00 
   -80.0     0.00 
   -76.0     0.00 
   -72.0     0.00 
        """
        # open and read all lines
        f = open( dataDir, 'r')
        # read
        lines = f.readlines()
        f.close()
        xs = []
        ys = []
        telIndex = 0
        date = ""
        datadir = ""
        degrees = 4.
        coordType = "Galactic"   # default coordinate is Galactic Latitude
        
        # for all lines in file
        for oneline in lines:
            # remove extra spaces
            aline = " ".join(oneline.split())
            aChar = aline[0]
            lineparts = aline.split(" ")
            nparts = len(lineparts)
            #ignore blank, partial lines
            if nparts < 1:
                continue
            #print(lineparts)
            if lineparts[0] == "#DATE":
                date = lineparts[2]
            elif lineparts[0] == "#TELINDEX":
                telIndex = int(lineparts[2])
            elif lineparts[0] == "#DATADIR":
                dataDir = lineparts[2]
            elif lineparts[0] == "#BINWIDTH":
                degree = float( lineparts[2])
            elif lineparts[0] == "#COORD":
                coordType = str( lineparts[2])
            elif aChar == "#":
                continue
            if nparts == 2:
                xs.append( float(lineparts[0]))
                ys.append( float(lineparts[1]))
        # end for all lines

        # now convert to arrays and transfer 
        self.xs = np.array( xs)
        self.ys = np.array( ys)
        # because the histogram was previously computed these are also
        # the centers and values
        self.centers = self.xs
        # counts are in seconds
        self.counts  = self.ys * 60. # convert minutes to seconds
        self.normals = self.ys / 1440.  # normalized fractions of a day
        self.date = date
        self.dataDir = dataDir
        self.degree = degree
        self.total_time_sec = np.sum( self.ys) * 86400.
        self.coord = coordType
        if verbose:
            n = len(self.centers)
            print("N: %2d %s Latitudes (%.1f to %.1f)" % \
                  (n, coordType, self.centers[0], self.centers[n-1]))
            nMax = np.argmax( self.normals)
            print("   %2d Max Obs. Time %.1f at %.1f deg" % \
                  (nMax, self.normals[nMax], self.centers[nMax]))

        return date, dataDir, telIndex, degree, self.xs, self.ys
    # end of readHistogram()

    def plotCounts(self, title="Latitude Histogram", date="", show=True, \
             plotType=ASTTYPE, color="", label="", verbose=False, \
             coordType = "Galactic Latitude (deg)", xlabel = ""
             ):
        """
        plotCounts() allows shows galactic distribution and
        diagnosis of issues with observations
        where:
        plotType - Integer - ASTTYPE - then duration of observation
                             EVETYPE - count of events in interval
        xlabel = string units of plot
        label  = annotation of plot, often az,el or date range
        """
        # convert fraction of day to minutes
        if plotType == ASTTYPE: 
            self.normals = self.normalized() * 1440.
        else:
            self.normals = self.counts
            
        plt.figure(figsize=(8, 6))
        if color == "":
            color = "dodgerblue"
        nCenter = len( self.centers)
        nValue = len( self.normals)
        if verbose: 
            print("In Galactic Histogram: %s" % (label))
            print("N: %3d latitudes (%.1f to %.1f)" % \
                  (nCenter, self.centers[0], self.centers[nCenter-1]))
            print("N: %3d Values    (%.1f to %.1f)" % \
                  (nValue, self.normals[0], self.normals[nValue-1]))
            nMax = np.argmax( self.normals)
            print("For type %s: Max is %.1f at Latitude %.1f deg" % \
                  (plotType, self.normals[nMax], self.centers[nMax]))
            
        if nCenter != nValue:
            n = min(nCenter,nValue)
            self.centers = self.centers[0:n-1]
            self.normals = self.normals[0:n-1]
        if label == "":
            plt.bar(self.centers, self.normals, width=self.bin_width, \
                align="center", edgecolor="black", color=color)
        else:
            plt.bar(self.centers, self.normals, width=self.bin_width, \
                align="center", edgecolor="black", color=color, \
                label=label)
        plt.xlabel(xlabel, fontsize=18)
        if plotType == EVETYPE:
            plt.ylabel("Event Counts",fontsize=18)
        else:
            plt.ylabel("Observing Time (Minutes)",fontsize=18)
        plt.xticks(fontsize=14)
        plt.yticks(fontsize=14)
        histmax = max( self.normals)
        plt.text( -90., histmax*.95, date, fontsize=18)
        plotTitle = title
        plt.title(plotTitle, fontsize=18)
        # annoate plot with date
        plt.grid(True, linestyle="--", alpha=0.5)
        plt.legend()
        
        # print("Check of Scaling: %7.1f" % (norm_hist.sum()))
        if show:
            plt.show()
            # end of plot
        return self.centers, self.normals

def plot(title="Latitude Histogram", date="", show=True, \
         plotType=ASTTYPE, color="", label="", coordType="Galactic",
         xlabel = ""):
    """
    callable function to plot read values
    """
    centers, norm_hist = plotCounts(self, title=title, date=date, show=show, \
                                    plotType=plotType, color=color, \
                                    label=label, verbose=verbose, \
                                    coordType=coordType, xlabel=xlabel)
    return centers, norm_hist

def createLogName( logDirectory, date, telIndex, coordType="Galactic"):
    # assume date string has format 26May28
    # will separate measurement logs into years, months then days
    dateYear = str(date[0:2])    # two digits of year in date string: 26
    yearMonth = str(date[0:5])   # get Year+Month:  26May
    # create /home/karl/daily/2026/26May/26May28 string
    fullPath = logDirectory + "/20" + dateYear + "/" + yearMonth + "/" + date
    # create the directories leading to the log file
    fullpath.fullpath( fullPath)
    # finally prepare to write log file
    fullPath = fullPath + ("/%s-Histogram-%s-%02d.log" % (coordType, date, telIndex))
    return fullPath

def writeHistogram( logDirectory, date, dataDir, telIndex, degree, \
                    centers, norm_hist, coordType = "Galactic"):
    """
    Write out the histogram of Observation Durations verse galactic Latitudes
    """
    fullPath = createLogName( logDirectory, date, telIndex, coordType=coordType)
    f = open( fullPath, 'w')
    f.write("#DATE     = %s \n" % (date))
    f.write("#TELINDEX = %d \n" % (telIndex))
    f.write("#DATADIR  = %s \n" % (dataDir))
    f.write("#BINWIDTH = %8.1f / Degrees \n" % (degree))
    f.write("#COORD    = %s \n" % (coordType))

    nHist = len( norm_hist)
    f.write("#Center   Duration \n")
    if coordType == "Hours":
        f.write("#(hours)    (min)  \n")
    else:
        f.write("# (deg)     (min)  \n")
    for iii in range( nHist):
        f.write("%8.1f %8.2f \n" % \
                (centers[iii], norm_hist[iii]))
# end of writeHistogram()
    return


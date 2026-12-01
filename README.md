# Diel-Rhythms-of-Svalbard-Seabirds---Bioacoustics
This project is investigating diel rhythms in the activity of seabird breeding colonies under constant daylight in Svalbard, using passive acoustic monitoring (PAM) and time-lapse camera data. Additionally, we are testing whether colonies respond to Arctic fox presence.
All data was collected in the summer of 2026 in Kongsfjorden, Svalbard. This analysis is work-in-progress, so not everything has been verified!

## SvalbardBird_Detector.R
Applies the birdNET CNN (Cornell Lab of Ornithology, https://birdnet.cornell.edu/about/) to acoustic recordings, and identifies all instances of calls from a pre-defined list of birds likely to be present in the Kongsfjorden area.  

## SvalbardBird_Plotter.R
Uses outputs from SvalbardBird_Detector.R and produces simple graphs of when individual calls were detected.

## Visualisation.R
For calculating and visualising a number of acoustic measures and indices which are likely to track with overall kittiwake acoustic activity at a colony.

## Data Files
Sample data for running these scripts can be found on FigShare: https://figshare.com/s/401d677fed9835f07560
SvalbardBird_Detector.R uses AudioMoth10_Sample (5 1hr files from an Atlantic puffin colony).
Visualiser.R uses AudioMoth15_Sample (3 1hr files from a Black-legged kittiwake colony).
The scripts currently assume that these folders are in the working directory.

The real data (to be shared in the future) is spread across 4 sampling sites, with 3-4 days of consecutive 1hr recordings for each site.

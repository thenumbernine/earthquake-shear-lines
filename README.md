[![Donate via Stripe](https://img.shields.io/badge/Donate-Stripe-green.svg)](https://buy.stripe.com/00gbJZ0OdcNs9zi288)<br>
[![BuyMeACoffee](https://img.shields.io/badge/BuyMeA-Coffee-tan.svg)](https://buymeacoffee.com/thenumbernine)<br>

### [Earthquakes Aligning Along Geodesics Facebook Page](https://web.facebook.com/earthquakes.aligning.along.geodesics)

# Earthquake Geodesic Visualizer

Select a quake and it will show you all geodesics through it and any two other quakes found within some window of time,
within some angle threshold.

![pic1.png](pics/pic1.png)
![pic2.png](pics/pic2.png)
![pic3.png](pics/pic3.png)
![pic4.png](pics/pic4.png)
![pic5.png](pics/pic5.png)
![pic6.png](pics/pic6.png)

# still to calc:

- graph how many quakes have the sun or moon within 5 degrees ... tighten constraints and test all planets?
- calculate & graph how many quakes are on geodesics that also go through the sun or moon within .... 1 degree? 0.1 degree? idk?
- make a graph, per quake, of the falloff of "quakeAlignWithPreviousGeodesicAngleThreshold" - number of geodesics that align with this quake vs the threshold angle size.
	... because I've got it as tight as 0.1 degrees and every single quake still aligns with geodesics ... i.e. for every quake, there's 2 or more other quakes on Earth already forming a straight line with it.
- make a heatmap of *all geodesics* formed from 0.1 degrees & +/- 3 days
- bin graph of angles that the 3 quakes used form a 0.1 degree separation geodesic are apart ... 30 90 120 150 showed up very often
- graph how often torque radial integral isobars lines up with geodesics ...

# still to program:

- use bisect method for esarch for time windows in the earthquakes and flares data
- add LLSVP from somewhere
- add GRACE GPB ... from somewhere
- add all that NOAA calcs like geoid etc overlays
- add live satellite overlays and calculations for gradients of cloud cover ....

- track individual points o the surface / select a quake to trac to show you min-angle-to-geodesic of (like I'm doing for planets already)
- when creating geodesics, filter out identical pairs to prevent those huge alpha stacking over high-quantity (low-magnitude) areas
	- make this optional
- click to select point and geodesic
- calibrate julianDay calculator
- should I just store all planet angles at all earthquake & flare times?
- S.H. basis for calcs?  If I add GBP data, that's already in SH coefficients ...

- heatmap calculations ...
... we can use FBO / float buffer and:
	- equirectangular is most simple
	- or cubemap to reduce polar distortion (but still has some distortion at cube edges)
	- or myrihedral projection to make it no distortion

- compare with length of day https://hpiers.obspm.fr/eoppc/eop/eopc04/eopc04.1962-now

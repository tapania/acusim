# Pilari II · floorstanding speaker experiment

Build one column first. The selected trial uses a 460 mm woofer axis, 490 mm straight tube and 230 Hz electrical split. The first pressure mode has a node near mid-height. The lower source also moves the floor cancellation away from the head's first dip. Check both effects before adding internal absorbers.

## Reproduce

From the repository root with NumPy and SciPy installed, run the following. Omit `--cad` without CadQuery and ezdxf. Set `--screen` without `--cad` for the network-only study. Use a fresh output directory for each run.

```sh
make -j4 all python
export PYTHONPATH="$PWD/python" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m acusim.studio design --head studies/pilari/head.csv --out build/Pilari-II --cad
python studies/pilari/vertical.py build/Pilari-II
build/acusim validate build/Pilari-II/assembly.json
build/acusim diagnose build/Pilari-II/column.json
```

[Model contracts and calibration](../../docs/studio.md) · [Search and gates](../../python/acusim/studio/optimize.py) · [Manufacturing geometry](../../python/acusim/studio/fabricate.py)

The 10 Hz table is a resampling of a prior synthetic Kierre sealed-head study with a 0.70 mm slit array, SB13 cone, cavity termination and isolated-head BEM. Cubic interpolation differs from the original 0.5 Hz table by less than 0.000003 Pa per pressure component. There are no measured speaker responses here. The alternative 3D assembly uses a rigid rectangular closed test head with a 2.25 L net rear chamber. The [Tang Band W6-1139SIF](https://www.tb-speaker.com/en/products/detail/194) model uses the component parameter set and checks a second fit from Fs, Vas and Qes. Two nominal air masses are removed from each Mms. The [SB13PFCR25-4-COAX](https://sbacoustics.com/product/5-sb13pfcr25-4-coax/) mid is the only driven part of the coax in the assembly.

## Results and decisions

With the default seed the sampler evaluated 142 geometries and three controls, each at nine splits from 150 to 230 Hz. A geometry can repeat. The Pareto frontier shortlists 12 distinct finalists for paired robustness testing. The original, prior concept and selected trial have independently aligned gain and delay, held fixed through all stress cases. Objective weights are engineering choices. The optimizer has no information about the listening room.

| Design | Direct span, dB | Median floor dip, dB | 10th percentile dip, dB | Peak mid travel, mm |
|---|---:|---:|---:|---:|
| Original 681 / 530 / 150 | 4.38 | −5.72 | −10.77 | 0.64 |
| Prior 470 / 530 / 200 | 3.21 | −4.07 | −7.75 | 0.35 |
| Trial 460 / 490 / 230 | 2.50 | −3.38 | −5.72 | 0.26 |

This table uses the segmented model, equal-path woofer pair, isolated head and floor image. Direct span is peak to peak over 100–400 Hz before tonal EQ at 2.215 m and 1 m ear height. Travel is one-way peak for 90 dB equivalent at 1 m on each tone. The vent metric now includes propagation to the reference seat. The original layout with only the split moved to 230 Hz performs poorly, with 7.40 dB direct span. The trial trades about 0.55 dB of modelled 30 Hz output ceiling for a better handoff. The isolated sine ceiling uses 18 V RMS and 5 A per coil, 90 W combined, 11.5 mm excursion and 17 m/s peak port velocity at segment ends. Neither noise nor compression follows directly from that screen.

- **cases.json** includes all comparisons. Find the worst relative dip from 140–340 Hz for each of 36 held cases, then take percentiles across those minima. The CSV curves instead show percentiles at each frequency. The 36 cases combine three distances, four ear heights and three floor reflection factors. The 24 Latin hypercube holdouts plus the alternate driver fit test manufacturing and loss assumptions. All 25 trial cases meet the study gates. These are deterministic scenarios, not production yield.
- **bem-*.json** contain a second check with 444 and 800 triangles, both rigid enclosures and coupled radiator loads, approximate square piston patches, and direct and reflected paths via finite pressure probes. On the finer mesh the original / prior / trial direct spans are 6.18 / 5.10 / 4.45 dB. Median dips are −5.57 / −3.55 / −2.92 dB. Differences between models exceed some incremental gains. There is no plinth loading, vibration feedback, full room or tweeter. See vertical.json for the separate higher crossover test. At −30° elevation the deepest departure over 150–560 Hz increases from 4.0 to 7.4 dB when raising the trial split to 300 Hz.
- **trial-dsp.json** is for low-level evaluation only. Assume equal amplifier gains. The bass channels use the same polarity for simultaneous outward motion. The 22 Hz fourth-order Butterworth high-pass protects below tuning. Apply the 230 Hz LR4 crossover, −0.056 dB bass trim and 39 samples head delay at 48 kHz. SOS rows use [b0,b1,b2,1,a1,a2] with negative feedback. The optional common cut is fitted only to alternate 3D model bins over 100–400 Hz. Leave it disabled pending measurements. Do not send this head signal directly to the tweeter. A separate protective high-pass, measured upper crossover, gain calibration and limiters remain essential.
- **cartridge.json** tests 180 physical choices against the closed rectangular reference. The best average directionality still misses the −12 dB worst-frequency rear target. Check side-test.stl only on a separate fixture with a 60 × 50 mm aperture on each side, 50 mm behind the face and an upstream sheet of 70 Pa s/m referred to open area. The existing sealed Kierre stays intact.
- **guide.json** ranks 36 removable ring profile candidates against a six-angle target. The ring improves held relative error from 3.85 to 3.50 dB. The fine 3D check differs from axisymmetric FEM by 0.47 dB RMS. Its coarse mesh has unacceptable power error. Confirm a 142 mm clear flange and physical cone clearance before mounting a test ring. The stationary throat and cone approximation cannot determine tweeter sensitivity or crossover phase.
- **absorber.json** is a separate 120 mm closed-line fixture. Test three 60 × 83.33 mm cavities of depths 6, 10 and 16 mm with one eight-slot neck plate each, nominal gap 0.9 mm. The Bayesian experiment selector first requests a different, more informative coupon. Change the plate gap to 0.7 mm for that trial and use three 6 mm cups. Calibrate slit width and measure cavity pressure before installing any cartridge.
- **panels.json** compares 180 mm square coupons with assumed material properties. The printed casting mould has two 1.5 mm skins and an 8 mm fill space. Validate adhesion, moisture loss, leaks and resonances on a coupon. The material model assumes perfect bonding. The uninterrupted bay estimate excludes the woofer cutout. The complete wall may behave differently.
- **room-example.json**, **balance-example.json** and **drive-scenarios.csv** use illustrative conditions. Synthetic motor mismatch, image-room paths, force-factor drop, stiffness rise, vent loss and copper temperature do not identify a real driver or room. The high-drive simulation includes the subsonic high-pass and trim, independently of the upper split. Do not copy example calibration values into firmware.

## Workshop

The STEP file represents one bass pedestal including motor clearance gauges. The DXF nests both bass cabinets on 1,220 × 2,440 × 19 mm MDF with 16 mm gaps. Profile the outside and cut the window braces, openings and holes using separate layers. Add cutter offsets, tabs and workholding in CAM. Use R10 vertical corner roundovers. Confirm stock thickness, hole patterns, side orientation and shoulder hardware on offcuts. The 18 mm rear feedthrough sits low. Keep it sealed.

- Each body is 224 × 318 × 780 mm with a 310 × 400 mm plinth. The side panels start 90 mm above the floor. Mark woofer centres 370 mm up the panel and 104 mm from its front edge. Use a Ø148 cutout and four holes on a Ø163.3 circle at 45° offsets after checking the basket. Use captive nuts and flat gaskets.
- Brace centres are 275 and 700 mm above the floor. The 90 ID / 96 OD tube runs from 71 to 561 mm, centred laterally and 70 mm rearward from cabinet centre. Keep the 46 mm exit gap open. The conservative motor gauge clears the tube by 6 mm along Y and the brace window leaves 3 mm to the tube at the rear. Verify the actual wiring, terminals, gasket and vent clearances. Net volume is estimated at 32.8 L.
- Retain the existing sealed Kierre head, mounting shoulder and 1,000 mm axis. The new exports cover the pedestal and test pieces. Existing head parts, trim, fasteners, wiring and anti-tip restraint are separate. Verify all loads and secure the tower before testing. The 3D model uses the 19 mm caps without cosmetic trim.
- First sweep impedance at low drive with the plinth in place. Measure each branch and their sum using a shared timing reference. Confirm crossover sum and reverse null over several listening heights. Inspect the 220–350 Hz vent output and the second axial mode around 460 Hz. Increase drive only after measuring excursion, compression, vibration and noise. Use real upper-driver measurements for the final crossover.

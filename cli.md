# Command Line Interface

Apart from the Python API, pylimer-tools provides a command line interface (CLI) for various functionalities.
This allows you to perform tasks directly from the terminal without writing Python scripts.

## Network Generation

Generate crosslinked polymer networks using Monte Carlo procedures.

### pylimer-generate-network

Generate a crosslinked polymer network using Monte Carlo procedure.

This command generates a crosslinked polymer network with specified parameters.
You must specify either –target-p (crosslinker conversion) or –target-wsol
(soluble fraction), but not both.

Example:

pylimer-generate-network –polymer-name PDMS –target-p 0.8 
<br/>
–n-chains-crosslinkers 100 –n-chains-1 200 –n-beads-per-chain-1 40 
<br/>
–seed 1 –target-file network.dat
<br/>

### Usage

```shell
pylimer-generate-network [OPTIONS]
```

### Options

### --polymer-name <polymer_name>

Name of the polymer to generate the network for

* **Options:**
  p6n | pbd20 | pbd98 | pc | pdms | pe | pe413 | peo | pet | pi20 | pi34 | pi50 | pi7 | pi75 | pib | pib413 | pom | ptfe | sbr | apea | aphma | apma | apmma | apoa | app | app348 | app413 | app463 | aps | apva | apams | cispbd | cispi | ipp | ips | spp

### --parameter-type <parameter_type>

Type of parameters to use for the polymer model. The generated bonds always have Gaussian statistics with the <b^2> of the parameters.

* **Options:**
  GAUSSIAN | KG_LJ | KUHN

### --target-p <target_p>

Target crosslinker conversion (p). Mutually exclusive with –target-wsol.

* **Range:**
  `0.0<=x<=1.0`

### --target-wsol <target_wsol>

Target soluble fraction (w_sol). Mutually exclusive with –target-p.

* **Range:**
  `0.0<=x<=1.0`

### --n-chains-crosslinkers <n_chains_crosslinkers>

Number of crosslinkers

* **Range:**
  `x>=0`

### --target-f <target_f>

Crosslinker functionality

* **Range:**
  `x>0.0`

### --n-solvent-chains <n_solvent_chains>

Number of solvent chains

* **Range:**
  `x>=0`

### --n-beads-per-solvent-chain <n_beads_per_solvent_chain>

Beads per solvent chain

* **Range:**
  `x>=0`

### --n-chains-1 <n_chains_1>

Number of chains

* **Range:**
  `x>=0`

### --n-beads-per-chain-1 <n_beads_per_chain_1>

Beads per chain

* **Range:**
  `x>=0`

### --n-chains-2 <n_chains_2>

Number of other chains

* **Range:**
  `x>=0`

### --n-beads-per-chain-2 <n_beads_per_chain_2>

Beads per other chain

* **Range:**
  `x>=0`

### --n-mono-chains <n_mono_chains>

Number of monofunctional chains

* **Range:**
  `x>=0`

### --n-mono-beads-per-chain <n_mono_beads_per_chain>

Beads per monofunctional chain

* **Range:**
  `x>=0`

### --n-beads-per-xlink <n_beads_per_xlink>

Beads per crosslinker (xlink)

* **Range:**
  `x>=1`

### --remove-wsol

Remove soluble fraction after generation

### --functionalize-discrete, --no-functionalize-discrete

Functionalize crosslinks discrete. Applicable to crosslinkers longer than one bead. If enabled, the crosslinker functionality is distributed in discrete chunks. If disabled, the crosslinker functionality is distributed randomly across the crosslinker beads.

### --disable-primary-loops

Disable primary loops in the network

### --disable-secondary-loops

Disable secondary loops in the network

### --z-score-std-mult <z_score_std_mult>

Z-score standard deviation multiplier for max distance

* **Range:**
  `x>0.0`

### --seed <seed>

Seed of the random number generator, for reproducible networks

* **Range:**
  `0<=x<=4294967295`

### --relax-crosslinks

Move the crosslinks to their force equilibrium before placing the beads

### --target-file <target_file>

**Required** Output file for the generated network

## Network Analysis

Analyze existing polymer networks to compute structural properties.

### pylimer-analyse-networks

Basic CLI application reading all passed files, outputting some stats on the structures therein

Arguments:
: - files: list of files to read

### Usage

```shell
pylimer-analyse-networks [OPTIONS] [FILES]...
```

### Options

### --crosslinker-type <crosslinker_type>

### --polymer-name <polymer_name>

Name of the polymer to use for parameter retrieval.

* **Options:**
  p6n | pbd20 | pbd98 | pc | pdms | pe | pe413 | peo | pet | pi20 | pi34 | pi50 | pi7 | pi75 | pib | pib413 | pom | ptfe | sbr | apea | aphma | apma | apmma | apoa | app | app348 | app413 | app463 | aps | apva | apams | cispbd | cispi | ipp | ips | spp

### --parameter-type <parameter_type>

Type of parameters to use for the polymer model.

* **Options:**
  GAUSSIAN | KG_LJ | KUHN

### Arguments

### FILES

Optional argument(s)

## LAMMPS Data Statistics

Compute basic statistics from LAMMPS data files.

### pylimer-basic-lammps-stats

Basic CLI application reading all passed files, outputting some stats on the structures therein

Arguments:
: - files: list of files to read

### Usage

```shell
pylimer-basic-lammps-stats [OPTIONS] [FILES]...
```

### Arguments

### FILES

Optional argument(s)

## Random Displacement

Randomly displace atoms in a structure file.

### pylimer-displace-randomly

Basic CLI application iterating all atoms in a file, displacing them by a bit.

Arguments:
: - file: The file to read (and write, with prefix “random-displaced-“)
  - max_displacement: The maximum displacement along each axis, in either direction

### Usage

```shell
pylimer-displace-randomly [OPTIONS] FILE [MAX_DISPLACEMENT]
```

### Arguments

### FILE

Required argument

### MAX_DISPLACEMENT

Optional argument

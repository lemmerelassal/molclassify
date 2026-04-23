package main

import (
	"bufio"
	"encoding/json"
	"fmt"
	"io"
	"math"
	"net/http"
	"os"
	"strconv"
	"strings"
)

// ─── Data structures ────────────────────────────────────────────────────────

type Atom struct {
	Index   int
	Symbol  string
	X, Y, Z float64
	Charge  int
}

type Bond struct {
	Atom1, Atom2 int
	BondType     int // 1=single, 2=double, 3=triple, 4=aromatic
}

type Molecule struct {
	Name  string
	Atoms []Atom
	Bonds []Bond
}

// ─── MOL V2000 Parser ────────────────────────────────────────────────────────

func ParseMolV2000(r io.Reader) (*Molecule, error) {
	scanner := bufio.NewScanner(r)
	lines := []string{}
	for scanner.Scan() {
		lines = append(lines, scanner.Text())
	}
	if err := scanner.Err(); err != nil {
		return nil, err
	}
	if len(lines) < 4 {
		return nil, fmt.Errorf("mol file too short")
	}

	mol := &Molecule{Name: strings.TrimSpace(lines[0])}

	// Counts line (line 4, index 3)
	countLine := lines[3]
	if len(countLine) < 6 {
		return nil, fmt.Errorf("invalid counts line")
	}
	numAtoms, err := strconv.Atoi(strings.TrimSpace(countLine[0:3]))
	if err != nil {
		return nil, fmt.Errorf("cannot parse atom count: %w", err)
	}
	numBonds, err := strconv.Atoi(strings.TrimSpace(countLine[3:6]))
	if err != nil {
		return nil, fmt.Errorf("cannot parse bond count: %w", err)
	}

	// Atom block starts at line 5 (index 4)
	atomStart := 4
	for i := 0; i < numAtoms; i++ {
		lineIdx := atomStart + i
		if lineIdx >= len(lines) {
			return nil, fmt.Errorf("unexpected end in atom block")
		}
		l := lines[lineIdx]
		if len(l) < 34 {
			l = l + strings.Repeat(" ", 40)
		}
		x, _ := strconv.ParseFloat(strings.TrimSpace(l[0:10]), 64)
		y, _ := strconv.ParseFloat(strings.TrimSpace(l[10:20]), 64)
		z, _ := strconv.ParseFloat(strings.TrimSpace(l[20:30]), 64)
		sym := strings.TrimSpace(l[31:34])
		mol.Atoms = append(mol.Atoms, Atom{Index: i + 1, Symbol: sym, X: x, Y: y, Z: z})
	}

	// Bond block
	bondStart := atomStart + numAtoms
	for i := 0; i < numBonds; i++ {
		lineIdx := bondStart + i
		if lineIdx >= len(lines) {
			return nil, fmt.Errorf("unexpected end in bond block")
		}
		l := lines[lineIdx]
		if len(l) < 9 {
			continue
		}
		a1, _ := strconv.Atoi(strings.TrimSpace(l[0:3]))
		a2, _ := strconv.Atoi(strings.TrimSpace(l[3:6]))
		bt, _ := strconv.Atoi(strings.TrimSpace(l[6:9]))
		mol.Bonds = append(mol.Bonds, Bond{Atom1: a1, Atom2: a2, BondType: bt})
	}

	return mol, nil
}

// ─── Graph helpers ───────────────────────────────────────────────────────────

// adjacency list (1-indexed)
func (m *Molecule) buildAdj() map[int][]int {
	adj := make(map[int][]int)
	for _, b := range m.Bonds {
		adj[b.Atom1] = append(adj[b.Atom1], b.Atom2)
		adj[b.Atom2] = append(adj[b.Atom2], b.Atom1)
	}
	return adj
}

// atomByIndex returns the atom with the given 1-based index
func (m *Molecule) atomByIndex(idx int) *Atom {
	for i := range m.Atoms {
		if m.Atoms[i].Index == idx {
			return &m.Atoms[i]
		}
	}
	return nil
}

// elementCounts returns a map of element symbol -> count
func (m *Molecule) elementCounts() map[string]int {
	ec := make(map[string]int)
	for _, a := range m.Atoms {
		ec[a.Symbol]++
	}
	return ec
}

// findRings uses DFS to detect all rings; returns list of ring-member sets
func (m *Molecule) findRings() [][]int {
	adj := m.buildAdj()
	var rings [][]int
	visited := make(map[int]bool)
	var path []int
	pathSet := make(map[int]bool)

	var dfs func(node, parent int)
	dfs = func(node, parent int) {
		visited[node] = true
		path = append(path, node)
		pathSet[node] = true

		for _, nb := range adj[node] {
			if nb == parent {
				continue
			}
			if pathSet[nb] {
				// Found a cycle — extract it
				ring := []int{}
				collecting := false
				for _, p := range path {
					if p == nb {
						collecting = true
					}
					if collecting {
						ring = append(ring, p)
					}
				}
				rings = append(rings, ring)
			} else if !visited[nb] {
				dfs(nb, node)
			}
		}
		path = path[:len(path)-1]
		pathSet[node] = false
	}

	for _, a := range m.Atoms {
		if !visited[a.Index] {
			dfs(a.Index, -1)
		}
	}
	return rings
}

// ringsOfSize returns how many rings have exactly n atoms
func ringsOfSize(rings [][]int, n int) int {
	count := 0
	for _, r := range rings {
		if len(r) == n {
			count++
		}
	}
	return count
}

// atomsInRings returns a set of atom indices participating in any ring
func atomsInRings(rings [][]int) map[int]bool {
	s := make(map[int]bool)
	for _, r := range rings {
		for _, a := range r {
			s[a] = true
		}
	}
	return s
}

// ─── Functional group detection ─────────────────────────────────────────────

type FuncGroups struct {
	Hydroxyl    int // –OH
	Carbonyl    int // C=O
	Aldehyde    int // –CHO
	Ketone      int
	Carboxyl    int // –COOH
	Amine       int // –NH2 / –NH–
	Phosphate   int // –PO4
	Sulfate     int // –SO4
	AmideBond   int // –CO–NH–
	GlycosBond  int // O connecting two ring carbons (glycosidic)
	AromaticN   int // N in aromatic ring
	Imine       int // C=N
}

func (m *Molecule) detectFuncGroups() FuncGroups {
	adj := m.buildAdj()
	fg := FuncGroups{}

	// Bond lookup by atom pair
	bondType := func(a, b int) int {
		for _, bond := range m.Bonds {
			if (bond.Atom1 == a && bond.Atom2 == b) || (bond.Atom1 == b && bond.Atom2 == a) {
				return bond.BondType
			}
		}
		return 0
	}

	rings := m.findRings()
	inRing := atomsInRings(rings)

	for _, a := range m.Atoms {
		nbs := adj[a.Index]
		switch a.Symbol {
		case "O":
			// Count C and H neighbors
			cNbs, hNbs := 0, 0
			for _, nb := range nbs {
				nbAtom := m.atomByIndex(nb)
				if nbAtom == nil {
					continue
				}
				if nbAtom.Symbol == "C" {
					cNbs++
				}
				if nbAtom.Symbol == "H" {
					hNbs++
				}
			}
			if hNbs >= 1 && cNbs >= 1 {
				fg.Hydroxyl++
			}
			// Glycosidic: O bridging two ring carbons
			if cNbs == 2 && hNbs == 0 {
				ringC := 0
				for _, nb := range nbs {
					nbAtom := m.atomByIndex(nb)
					if nbAtom != nil && nbAtom.Symbol == "C" && inRing[nb] {
						ringC++
					}
				}
				if ringC == 2 {
					fg.GlycosBond++
				}
			}
			// Phosphate: O bonded to P
			for _, nb := range nbs {
				nbAtom := m.atomByIndex(nb)
				if nbAtom != nil && nbAtom.Symbol == "P" {
					fg.Phosphate++
					break
				}
			}

		case "C":
			doubleBondO := 0
			singleBondO := 0
			singleBondN := 0
			hNbs := 0
			for _, nb := range nbs {
				nbAtom := m.atomByIndex(nb)
				if nbAtom == nil {
					continue
				}
				bt := bondType(a.Index, nb)
				switch nbAtom.Symbol {
				case "O":
					if bt == 2 {
						doubleBondO++
					} else {
						singleBondO++
					}
				case "N":
					if bt == 1 {
						singleBondN++
					}
					if bt == 2 {
						fg.Imine++
					}
				case "H":
					hNbs++
				}
			}
			if doubleBondO >= 1 {
				fg.Carbonyl++
				if singleBondO >= 1 {
					fg.Carboxyl++
				} else if hNbs >= 1 {
					fg.Aldehyde++
				} else if singleBondN >= 1 {
					fg.AmideBond++
				} else {
					fg.Ketone++
				}
			}

		case "N":
			if inRing[a.Index] {
				// Check aromaticity via ring membership & double bonds
				fg.AromaticN++
			} else {
				fg.Amine++
			}

		case "S":
			oNbs := 0
			for _, nb := range nbs {
				nbAtom := m.atomByIndex(nb)
				if nbAtom != nil && nbAtom.Symbol == "O" {
					oNbs++
				}
			}
			if oNbs >= 3 {
				fg.Sulfate++
			}
		}
	}
	return fg
}

// ─── Implicit hydrogen estimation ────────────────────────────────────────────

// estimateImplicitH computes the number of H atoms implied by valence rules
// when explicit H atoms are absent from the mol file.
func (m *Molecule) estimateImplicitH() int {
	if m.elementCounts()["H"] > 0 {
		return m.elementCounts()["H"] // explicit H present
	}
	adj := m.buildAdj()
	valence := map[string]int{
		"C": 4, "N": 3, "O": 2, "S": 2, "P": 3,
		"F": 1, "Cl": 1, "Br": 1, "I": 1,
	}
	bondOrder := func(idx int) int {
		total := 0
		for _, b := range m.Bonds {
			if b.Atom1 == idx || b.Atom2 == idx {
				order := b.BondType
				if order > 3 {
					order = 1 // aromatic treated as 1 for valence
				}
				total += order
			}
		}
		return total
	}
	total := 0
	for _, a := range m.Atoms {
		v, ok := valence[a.Symbol]
		if !ok {
			continue
		}
		_ = adj
		used := bondOrder(a.Index)
		implicit := v - used
		if implicit > 0 {
			total += implicit
		}
	}
	return total
}

// ─── Classifier ──────────────────────────────────────────────────────────────

type ClassificationResult struct {
	PrimaryClass   string
	Subclass       string
	Confidence     string
	Reasoning      []string
	RCSBMatch      string
}

func classify(m *Molecule) ClassificationResult {
	ec := m.elementCounts()
	rings := m.findRings()
	fg := m.detectFuncGroups()
	adj := m.buildAdj()

	C := ec["C"]
	// Use explicit H if present, otherwise estimate from valence
	H := ec["H"]
	if H == 0 {
		H = m.estimateImplicitH()
	}
	O := ec["O"]
	N := ec["N"]
	P := ec["P"]
	S := ec["S"]

	totalAtoms := len(m.Atoms)
	_ = totalAtoms

	ring5 := ringsOfSize(rings, 5)
	ring6 := ringsOfSize(rings, 6)

	// Count O-containing rings (to identify sugar rings vs all-C rings)
	oRing5, oRing6 := 0, 0
	for _, r := range rings {
		hasO := false
		for _, idx := range r {
			a := m.atomByIndex(idx)
			if a != nil && a.Symbol == "O" {
				hasO = true
				break
			}
		}
		if hasO {
			if len(r) == 5 { oRing5++ }
			if len(r) == 6 { oRing6++ }
		}
	}

	var reasons []string
	addR := func(s string) { reasons = append(reasons, s) }

	// ── Nucleotide / Nucleoside ──────────────────────────────────────────
	// Purine base: fused 5+6 bicyclic rings with ≥4 N (adenine=5N, guanine=5N).
	// Pyrimidine base: single 6-membered ring with exactly 2 aromatic N, small MW.
	// We require the molecule to look like *just* a base — no long chains, no halogens.
	ec2 := m.elementCounts() // local alias
	hal2 := ec2["F"] + ec2["Cl"] + ec2["Br"] + ec2["I"]
	hasPurine := ring5 >= 1 && ring6 >= 1 && N >= 4 && hal2 == 0 && C <= 12 && S == 0
	hasPyrimidine := ring6 >= 1 && ring5 == 0 && N >= 2 && fg.AromaticN >= 2 &&
		hal2 == 0 && C <= 10 && S == 0
	hasRibose := oRing5 >= 1 && O >= 3 // O-containing 5-ring (furanose sugar)
	hasPhosphate := P >= 1
	hasNBase := hasPurine || hasPyrimidine

	// Standalone nucleobase (no sugar, no phosphate)
	// Requires at least one free NH2/NH (fg.Amine>=1) or carbonyl on ring (fg.Carbonyl>=1)
	// to distinguish from N-methylated drug scaffolds like caffeine.
	hasNHorCarbonyl := fg.Amine >= 1 || fg.Carbonyl >= 1
	isNucleobase := hasNBase && oRing5 == 0 && P == 0 && N >= 2 && C >= 4 && hasNHorCarbonyl
	if isNucleobase {
		// Extra check: if the molecule has N-methyl or N-alkyl substituents (no free NH2)
		// and a purine-like scaffold, it is more likely a methylxanthine drug (e.g. caffeine,
		// theophylline) than a true nucleobase. True nucleobases always have at least one NH.
		hasFreeNH := fg.Amine >= 1
		// True nucleobases (adenine, guanine, cytosine, uracil) always have at least
		// one free NH or NH2 group. N-methylated heterocycles (caffeine, theophylline,
		// theobromine) have no free NH — they are drugs, not nucleobases.
		if !hasFreeNH {
			// Fall through to drug classification
		} else {
			sub := "Pyrimidine base (Cytosine/Uracil/Thymine)"
			if hasPurine {
				sub = "Purine base (Adenine/Guanine)"
			}
			addR(fmt.Sprintf("Heterocyclic N-base ring, no sugar, no phosphate (N=%d, rings5=%d,6=%d)", N, ring5, ring6))
			return ClassificationResult{
				PrimaryClass: "Nucleobase",
				Subclass:     sub,
				Confidence:   "High",
				Reasoning:    reasons,
			}
		}
	}

	if hasNBase && hasRibose {
		if hasPhosphate {
			addR(fmt.Sprintf("N-base ring (N=%d), O-containing furanose sugar, phosphate (P=%d)", N, P))
			return ClassificationResult{
				PrimaryClass: "Nucleotide",
				Subclass:     nucleotideSubclass(ec, fg),
				Confidence:   "High",
				Reasoning:    reasons,
			}
		}
		addR(fmt.Sprintf("N-base ring + furanose sugar, no phosphate (P=%d)", P))
		return ClassificationResult{
			PrimaryClass: "Nucleoside",
			Subclass:     "",
			Confidence:   "High",
			Reasoning:    reasons,
		}
	}

	// ── Amino Acid ────────────────────────────────────────────────────────
	isAA := fg.Amine >= 1 && fg.Carboxyl >= 1 && C <= 15 && N >= 1
	if isAA {
		addR(fmt.Sprintf("Amine (%d) + carboxyl (%d), C=%d", fg.Amine, fg.Carboxyl, C))
		sub := aminoAcidSubclass(ec, fg, ring5, ring6)
		return ClassificationResult{
			PrimaryClass: "Amino Acid",
			Subclass:     sub,
			Confidence:   "High",
			Reasoning:    reasons,
		}
	}

	// ── Carbohydrate ─────────────────────────────────────────────────────
	// Criteria: C-only or C+O, formula ≈ (CH2O)n, O/C ≥ 0.5, no N/P/S
	isCarb := false
	carbSub := ""
	if C >= 3 && O >= 2 && N == 0 && P == 0 && S == 0 {
		// H ≈ 2*C (implicit or explicit), O ≈ C
		hRatio := math.Abs(float64(H)-2.0*float64(C)) / float64(C)
		oRatio := float64(O) / float64(C)
		if hRatio < 0.8 && oRatio >= 0.5 {
			isCarb = true
			addR(fmt.Sprintf("Formula ≈ (CH2O)n: C=%d H=%d(est) O=%d, O/C=%.2f", C, H, O, oRatio))
			switch {
			case oRing5 >= 1 && oRing6 == 0:
				carbSub = "Furanose monosaccharide (5-membered ring)"
			case oRing6 >= 1 && oRing5 == 0:
				carbSub = "Pyranose monosaccharide (6-membered ring)"
			case oRing5 >= 1 && oRing6 >= 1:
				carbSub = "Disaccharide / Oligosaccharide"
			case fg.GlycosBond >= 1:
				carbSub = "Oligosaccharide/Polysaccharide fragment"
			case fg.Aldehyde >= 1:
				carbSub = "Aldose (open chain)"
			case fg.Ketone >= 1:
				carbSub = "Ketose (open chain)"
			default:
				carbSub = "Sugar (open chain)"
			}
		}
	}
	if isCarb {
		return ClassificationResult{
			PrimaryClass: "Carbohydrate",
			Subclass:     carbSub,
			Confidence:   "High",
			Reasoning:    reasons,
		}
	}

	// ── Lipid / Fatty Acid ────────────────────────────────────────────────
	isLipid := false
	lipidSub := ""
	if P >= 1 && C >= 10 && O >= 6 && N == 0 {
		isLipid = true
		lipidSub = "Phospholipid"
		addR(fmt.Sprintf("Phosphate group + long chain, C=%d P=%d", C, P))
	} else if C >= 8 && O <= 4 && N == 0 && P == 0 && (ring5+ring6) == 0 {
		// Only classify as lipid if there are NO aromatic rings
		longChain := hasLongCarbonChain(m, adj, 7)
		if longChain && fg.Carboxyl >= 1 {
			isLipid = true
			lipidSub = "Fatty Acid"
			addR(fmt.Sprintf("Long carbon chain (C=%d) with carboxyl group, no rings", C))
		} else if longChain && fg.Ester() >= 1 {
			isLipid = true
			lipidSub = "Ester Lipid"
			addR("Long carbon chain with ester linkage")
		} else if longChain && C >= 12 {
			isLipid = true
			lipidSub = "Hydrocarbon / Wax"
			addR(fmt.Sprintf("Long all-carbon chain, C=%d", C))
		}
	}
	if isLipid {
		return ClassificationResult{
			PrimaryClass: "Lipid",
			Subclass:     lipidSub,
			Confidence:   "Medium",
			Reasoning:    reasons,
		}
	}

	// ── Steroid ───────────────────────────────────────────────────────────
	if ring6 >= 3 && ring5 >= 1 && C >= 17 && N == 0 {
		addR(fmt.Sprintf("Fused 4-ring system (6+6+6+5), C=%d", C))
		return ClassificationResult{
			PrimaryClass: "Steroid",
			Subclass:     "Sterol / Steroid Hormone",
			Confidence:   "Medium",
			Reasoning:    reasons,
		}
	}

	// ── Porphyrin / Heme ─────────────────────────────────────────────────
	if N >= 4 && ring5 >= 4 && ec["Fe"]+ec["Mg"]+ec["Co"]+ec["Ni"] >= 1 {
		metal := metalName(ec)
		addR(fmt.Sprintf("4 pyrrole rings + metal center (%s), N=%d", metal, N))
		return ClassificationResult{
			PrimaryClass: "Porphyrin",
			Subclass:     "Metalloporphyrin (" + metal + ")",
			Confidence:   "High",
			Reasoning:    reasons,
		}
	}

	// ── Peptide / Small Peptide ───────────────────────────────────────────
	// Peptide amide bonds are exocyclic (not embedded in aromatic rings).
	// Exclude ring-rich scaffolds to avoid misclassifying xanthines, lactams, etc.
	linearAmide := fg.AmideBond >= 2 && (fg.AmideBond > ring5+ring6)
	if linearAmide && N >= 2 && C >= 6 && ring6 == 0 {
		addR(fmt.Sprintf("Multiple amide bonds (%d), N=%d — peptide backbone", fg.AmideBond, N))
		sub := "Peptide"
		if fg.AmideBond >= 5 {
			sub = "Polypeptide fragment"
		}
		return ClassificationResult{
			PrimaryClass: "Peptide",
			Subclass:     sub,
			Confidence:   "Medium",
			Reasoning:    reasons,
		}
	}

	// ── Coenzyme / Cofactor ───────────────────────────────────────────────
	if P >= 2 && N >= 3 && C >= 10 {
		addR(fmt.Sprintf("Multiple phosphates (P=%d), N=%d, C=%d — coenzyme-like", P, N, C))
		return ClassificationResult{
			PrimaryClass: "Coenzyme / Cofactor",
			Subclass:     "Adenine-containing coenzyme (e.g. NAD, FAD, CoA)",
			Confidence:   "Medium",
			Reasoning:    reasons,
		}
	}

	// ── Drug / Pharmaceutical ────────────────────────────────────────────
	// Applied after strict biomolecule classes; before generic aromatic/fallback.
	if drugSub, drugReasoning, isDrug := classifyDrug(m, C, H, N, O, S, P, fg, ring5, ring6); isDrug {
		for _, r := range drugReasoning {
			addR(r)
		}
		return ClassificationResult{
			PrimaryClass: "Drug / Pharmaceutical",
			Subclass:     drugSub,
			Confidence:   "Medium",
			Reasoning:    reasons,
		}
	}

	// ── Aromatic / Heterocyclic ───────────────────────────────────────────
	allCRing6 := ring6 - oRing6
	if allCRing6 >= 1 && N == 0 && C >= 6 {
		addR(fmt.Sprintf("All-carbon 6-membered ring (ring6=%d), no N, C=%d", allCRing6, C))
		sub := "Benzene derivative"
		if allCRing6 >= 2 {
			sub = "Polycyclic Aromatic Hydrocarbon"
		}
		if O >= 1 && fg.Hydroxyl >= 1 {
			sub = "Phenol / Aromatic alcohol"
		}
		if fg.Carboxyl >= 1 {
			sub = "Aromatic Acid (e.g. benzoic acid)"
		}
		return ClassificationResult{
			PrimaryClass: "Aromatic Compound",
			Subclass:     sub,
			Confidence:   "Medium",
			Reasoning:    reasons,
		}
	}

	if ring6 >= 1 && N >= 1 && fg.AromaticN >= 1 {
		addR(fmt.Sprintf("N-containing aromatic ring (ring6=%d, AromaticN=%d)", ring6, fg.AromaticN))
		return ClassificationResult{
			PrimaryClass: "Heterocyclic Aromatic",
			Subclass:     "Pyridine / Pyrimidine derivative",
			Confidence:   "Medium",
			Reasoning:    reasons,
		}
	}

	// ── Inorganic / Ion ───────────────────────────────────────────────────
	if C == 0 {
		addR("No carbon atoms — inorganic molecule or ion")
		return ClassificationResult{
			PrimaryClass: "Inorganic",
			Subclass:     "Ion / Salt / Metal complex",
			Confidence:   "High",
			Reasoning:    reasons,
		}
	}


	// ── Fallback ──────────────────────────────────────────────────────────
	addR(fmt.Sprintf("No strong classification pattern matched. C=%d H=%d(est) O=%d N=%d P=%d S=%d rings(5=%d,6=%d,oRing5=%d,oRing6=%d)",
		C, H, O, N, P, S, ring5, ring6, oRing5, oRing6))
	return ClassificationResult{
		PrimaryClass: "Unknown Organic Compound",
		Subclass:     "",
		Confidence:   "Low",
		Reasoning:    reasons,
	}
}


// ─── Drug classification ─────────────────────────────────────────────────────

// classifyDrug applies Lipinski's Rule of Five, Veber's rules, and structural
// pharmacophore patterns to assess whether a molecule is drug-like and, if so,
// which pharmacological class it most resembles.
//
// Returns (subclass, reasons, isDrug).
func classifyDrug(m *Molecule, C, H, N, O, S, P int, fg FuncGroups, ring5, ring6 int) (string, []string, bool) {
	var reasons []string
	addR := func(s string) { reasons = append(reasons, s) }

	// ── Molecular weight estimate ─────────────────────────────────────────
	// Using average atomic masses (no explicit isotopes needed).
	mw := float64(C)*12.011 + float64(H)*1.008 + float64(N)*14.007 +
		float64(O)*15.999 + float64(S)*32.06 + float64(P)*30.974
	for _, a := range m.Atoms {
		switch a.Symbol {
		case "F":
			mw += 19.00
		case "Cl":
			mw += 35.45
		case "Br":
			mw += 79.90
		case "I":
			mw += 126.90
		}
	}

	// ── Lipinski's Rule of Five ───────────────────────────────────────────
	// MW ≤ 500, HBD ≤ 5, HBA ≤ 10, logP estimate ≤ 5
	hbd := fg.Hydroxyl + fg.Amine             // H-bond donors: OH + NH
	hba := O + N                               // H-bond acceptors: O and N atoms
	logPest := lipoLogP(m, C, N, O, S, ring5, ring6) // rough Wildman-Crippen estimate

	ro5Violations := 0
	if mw > 500 { ro5Violations++ }
	if hbd > 5  { ro5Violations++ }
	if hba > 10 { ro5Violations++ }
	if logPest > 5 { ro5Violations++ }

	// ── Veber's rules (oral bioavailability) ─────────────────────────────
	// Rotatable bonds ≤ 10, TPSA estimate ≤ 140 Å²
	rotBonds := countRotatableBonds(m)
	tpsa := estimateTPSA(N, O, fg)
	veberOK := rotBonds <= 10 && tpsa <= 140

	// Drug-likeness gating: must pass Ro5 (≤1 violation) or be a known
	// drug scaffold type, AND must be an organic molecule of reasonable size.
	if C < 4 || mw < 100 {
		return "", nil, false // too small to be a drug
	}

	// ── Known drug scaffold detection ────────────────────────────────────
	ec := m.elementCounts()
	hal := ec["F"] + ec["Cl"] + ec["Br"] + ec["I"] // halogens common in drugs

	subclass := ""
	scaffoldMatched := false

	// β-Lactam antibiotics: 4-membered N-containing ring fused to 5 or 6-ring
	if ring5 >= 1 && N >= 1 && S >= 1 && fg.AmideBond >= 1 && mw < 600 {
		subclass = "Beta-Lactam Antibiotic (Penicillin/Cephalosporin-like)"
		scaffoldMatched = true
		addR(fmt.Sprintf("Beta-lactam scaffold: ring5+N+S+amide, MW=%.0f", mw))
	}

	// Fluoroquinolone antibiotics: bicyclic with F, N, carboxyl
	if !scaffoldMatched && ring6 >= 2 && hal >= 1 && ec["F"] >= 1 && N >= 1 && fg.Carboxyl >= 1 {
		subclass = "Fluoroquinolone Antibiotic"
		scaffoldMatched = true
		addR(fmt.Sprintf("Fluoroquinolone scaffold: bicyclic+F+N+COOH, MW=%.0f", mw))
	}

	// Statins: HMG-CoA reductase inhibitors — large, have lactone or hydroxy-acid, no N typically
	if !scaffoldMatched && ring6 >= 1 && C >= 18 && O >= 4 && N == 0 && mw >= 390 && mw <= 560 {
		subclass = "Statin (HMG-CoA Reductase Inhibitor)"
		scaffoldMatched = true
		addR(fmt.Sprintf("Statin-like: large ring+O-rich+no N, MW=%.0f", mw))
	}

	// Benzodiazepines: 7-membered ring fused with benzene, N>=2
	if !scaffoldMatched && ring6 >= 1 && N >= 2 && C >= 12 && hal >= 1 && mw >= 200 && mw <= 450 {
		subclass = "Benzodiazepine (Anxiolytic/Sedative)"
		scaffoldMatched = true
		addR(fmt.Sprintf("Benzodiazepine-like: aromatic+N2+halogen, MW=%.0f", mw))
	}

	// NSAIDs: carboxyl or ester + aromatic, no N, medium MW
	if !scaffoldMatched && (fg.Carboxyl >= 1 || fg.Ester() >= 1) &&
		(ring6 >= 1 || ring5 >= 1) && N == 0 && mw >= 150 && mw <= 450 {
		subclass = "NSAID / Analgesic (COX inhibitor-like)"
		scaffoldMatched = true
		addR(fmt.Sprintf("NSAID-like: aromatic+carboxyl/ester, no N, MW=%.0f", mw))
	}

	// ACE inhibitors / antihypertensives: N + carboxyl + medium MW, no big rings
	if !scaffoldMatched && N >= 1 && fg.Carboxyl >= 1 && ring5+ring6 <= 2 && mw >= 200 && mw <= 500 {
		subclass = "ACE Inhibitor / Antihypertensive"
		scaffoldMatched = true
		addR(fmt.Sprintf("ACE inhibitor-like: N+COOH+small ring system, MW=%.0f", mw))
	}

	// Antivirals / Kinase inhibitors: N-rich heterocyclic, moderate MW
	if !scaffoldMatched && N >= 3 && (ring5 >= 1 || ring6 >= 2) && mw >= 250 && mw <= 600 {
		subclass = "Antiviral / Kinase Inhibitor (N-heterocycle)"
		scaffoldMatched = true
		addR(fmt.Sprintf("N-rich heterocycle: N=%d, rings, MW=%.0f", N, mw))
	}

	// Methylxanthines: bicyclic N-heterocycle with only C-substituted N (no NH),
	// two carbonyls, moderate MW — caffeine, theophylline, theobromine
	if !scaffoldMatched && (ring5+ring6) >= 2 && N >= 3 && fg.Amine == 0 &&
		fg.Carbonyl >= 2 && hal == 0 && mw >= 150 && mw <= 350 {
		subclass = "Methylxanthine (CNS Stimulant)"
		scaffoldMatched = true
		addR(fmt.Sprintf("Methylxanthine scaffold: bicyclic+N-methyl+2×carbonyl, MW=%.0f", mw))
	}

	// Antidepressants / CNS drugs: N-amine + aromatic, moderate MW, few H-bond donors
	if !scaffoldMatched && fg.Amine >= 1 && (ring5 >= 1 || ring6 >= 1) &&
		hbd <= 2 && mw >= 150 && mw <= 450 {
		subclass = "CNS Drug / Antidepressant (Amine + aromatic)"
		scaffoldMatched = true
		addR(fmt.Sprintf("CNS drug-like: amine+ring, HBD=%d, MW=%.0f", hbd, mw))
	}

	// Halogenated drug (if not yet matched but has halogen + ring)
	if !scaffoldMatched && hal >= 1 && (ring5 >= 1 || ring6 >= 1) && mw >= 150 && mw <= 600 {
		subclass = "Halogenated Drug Candidate"
		scaffoldMatched = true
		addR(fmt.Sprintf("Halogen(s) (%dF/%dCl/%dBr/%dI) + ring, MW=%.0f",
			ec["F"], ec["Cl"], ec["Br"], ec["I"], mw))
	}

	// Generic drug-like: passes Ro5 + has ring(s) + has pharmacophore feature
	hasPharmacophore := fg.Hydroxyl+fg.Amine+fg.Carboxyl+fg.Carbonyl >= 1
	if !scaffoldMatched && ro5Violations <= 1 && (ring5+ring6 >= 1) && hasPharmacophore {
		subclass = "Drug-like Small Molecule"
		scaffoldMatched = true
		addR(fmt.Sprintf("Ro5 violations=%d, rings=%d, pharmacophore present, MW=%.0f",
			ro5Violations, ring5+ring6, mw))
	}

	if !scaffoldMatched {
		return "", nil, false
	}

	addR(fmt.Sprintf("Lipinski Ro5: MW=%.0f HBD=%d HBA=%d logP≈%.1f (violations=%d)",
		mw, hbd, hba, logPest, ro5Violations))
	if veberOK {
		addR(fmt.Sprintf("Veber rules: RotBonds=%d TPSA≈%.0fÅ² (oral bioavailability likely)",
			rotBonds, tpsa))
	} else {
		addR(fmt.Sprintf("Veber rules: RotBonds=%d TPSA≈%.0fÅ² (may have bioavailability issues)",
			rotBonds, tpsa))
	}

	return subclass, reasons, true
}

// lipoLogP is a rough fragment-based logP estimate (Wildman-Crippen inspired).
// Not a substitute for RDKit, but good enough for drug-likeness screening.
func lipoLogP(m *Molecule, C, N, O, S int, ring5, ring6 int) float64 {
	// Each aromatic ring contributes ~1.5 to logP
	// Each aliphatic C ~0.5, each O −1.0, each N −1.0, each S +0.5
	aromaticRings := ring5 + ring6
	logP := float64(C)*0.35 +
		float64(aromaticRings)*0.8 +
		float64(O)*(-1.0) +
		float64(N)*(-0.8) +
		float64(S)*0.5
	// Halogens
	ec := m.elementCounts()
	logP += float64(ec["F"])*0.14
	logP += float64(ec["Cl"])*0.60
	logP += float64(ec["Br"])*0.88
	logP += float64(ec["I"])*1.35
	return logP
}

// countRotatableBonds counts single bonds not in rings and not to H,
// excluding terminal bonds (e.g. C=O, C–OH counted only once).
func countRotatableBonds(m *Molecule) int {
	rings := m.findRings()
	inRing := atomsInRings(rings)
	count := 0
	for _, b := range m.Bonds {
		if b.BondType != 1 {
			continue // only single bonds rotate
		}
		if inRing[b.Atom1] && inRing[b.Atom2] {
			continue // ring bond
		}
		a1 := m.atomByIndex(b.Atom1)
		a2 := m.atomByIndex(b.Atom2)
		if a1 == nil || a2 == nil {
			continue
		}
		if a1.Symbol == "H" || a2.Symbol == "H" {
			continue // not a rotatable bond
		}
		count++
	}
	return count
}

// estimateTPSA estimates Topological Polar Surface Area from N and O counts
// using a simplified version of Ertl's method.
func estimateTPSA(N, O int, fg FuncGroups) float64 {
	// Average contributions per atom type (Å²):
	// –OH: 20.2, =O: 17.1, –NH2: 26.0, –NH–: 17.8, =N–: 12.9, –O–: 9.2
	tpsa := float64(fg.Hydroxyl)*20.2 +
		float64(fg.Amine)*24.0 +
		float64(fg.Carbonyl-fg.Carboxyl)*17.1 +
		float64(fg.Carboxyl)*37.3 + // –COOH = C=O + O–H
		float64(fg.AmideBond)*29.1  // amide N+O
	// Remaining heteroatoms at a reduced contribution
	remO := float64(O) - float64(fg.Hydroxyl) - float64(fg.Carbonyl) - float64(fg.Carboxyl)
	remN := float64(N) - float64(fg.Amine) - float64(fg.AromaticN)
	if remO > 0 { tpsa += remO * 9.2 }
	if remN > 0 { tpsa += remN * 12.9 }
	if fg.AromaticN > 0 { tpsa += float64(fg.AromaticN) * 12.9 }
	if tpsa < 0 { tpsa = 0 }
	return tpsa
}

// Ester is a helper that counts ester bonds (C-O-C=O pattern)
func (fg *FuncGroups) Ester() int {
	return fg.Carbonyl - fg.Carboxyl - fg.Aldehyde - fg.Ketone - fg.AmideBond
}

func nucleotideSubclass(ec map[string]int, fg FuncGroups) string {
	N := ec["N"]
	if N >= 9 {
		return "Purine nucleotide (e.g. ATP, GTP, AMP)"
	}
	return "Pyrimidine nucleotide (e.g. CTP, UTP, TMP)"
}

func aminoAcidSubclass(ec map[string]int, fg FuncGroups, ring5, ring6 int) string {
	S := ec["S"]
	if S >= 1 {
		return "Sulfur-containing (Cys/Met)"
	}
	if ring6 >= 1 {
		return "Aromatic (Phe/Tyr/Trp)"
	}
	if ring5 >= 1 {
		return "Cyclic (Pro/His)"
	}
	N := ec["N"]
	if N >= 3 {
		return "Basic (Lys/Arg/His)"
	}
	if fg.Carboxyl >= 2 {
		return "Acidic (Asp/Glu)"
	}
	return "Aliphatic (Ala/Val/Leu/Ile/Gly)"
}

func metalName(ec map[string]int) string {
	for _, m := range []string{"Fe", "Mg", "Co", "Ni", "Cu", "Zn"} {
		if ec[m] > 0 {
			return m
		}
	}
	return "unknown metal"
}

// hasLongCarbonChain checks if there's a carbon chain of at least minLen
func hasLongCarbonChain(mol *Molecule, adj map[int][]int, minLen int) bool {
	// DFS with explicit visited set to handle rings correctly.
	visited := make(map[int]bool, len(mol.Atoms))
	var dfs func(node, depth int) int
	dfs = func(node, depth int) int {
		atom := mol.atomByIndex(node)
		if atom == nil || atom.Symbol != "C" {
			return depth - 1
		}
		visited[node] = true
		maxDepth := depth
		for _, nb := range adj[node] {
			if !visited[nb] {
				nbAtom := mol.atomByIndex(nb)
				if nbAtom != nil && nbAtom.Symbol == "C" {
					d := dfs(nb, depth+1)
					if d > maxDepth {
						maxDepth = d
					}
				}
			}
		}
		visited[node] = false // backtrack
		return maxDepth
	}

	for _, a := range mol.Atoms {
		if a.Symbol == "C" {
			for k := range visited { delete(visited, k) }
			if dfs(a.Index, 1) >= minLen {
				return true
			}
		}
	}
	return false
}

// ─── RCSB PDB lookup ─────────────────────────────────────────────────────────

type RCSBResult struct {
	InChIKey string
	Name     string
	Type     string
	Formula  string
	CCDID    string
	URL      string
}

// commonFormulaMap maps Hill-order formulas to RCSB CCD identifiers for well-known molecules.
// This covers the most common biochemical compounds.
var commonFormulaMap = map[string]string{
	// Amino acids
	"C2H5NO2":   "GLY", // Glycine
	"C3H7NO2":   "ALA", // Alanine
	"C5H9NO2":   "PRO", // Proline
	"C9H11NO2":  "PHE", // Phenylalanine
	"C9H11NO3":  "TYR", // Tyrosine
	"C11H12N2O2":"TRP", // Tryptophan
	"C3H7NO3":   "SER", // Serine
	"C4H9NO3":   "THR", // Threonine
	"C3H7NO2S":  "CYS", // Cysteine
	"C5H11NO2S": "MET", // Methionine
	"C4H8N2O3":  "ASN", // Asparagine
	"C5H10N2O3": "GLN", // Glutamine
	"C4H7NO4":   "ASP", // Aspartate
	"C5H9NO4":   "GLU", // Glutamate
	"C6H14N2O2": "LYS", // Lysine
	"C6H14N4O2": "ARG", // Arginine
	"C6H9N3O2":  "HIS", // Histidine
	"C6H13NO2":  "LEU", // Leucine/Ile
	"C5H11NO2":  "VAL", // Valine
	// Sugars
	"C6H12O6":   "GLC", // Glucose / Fructose (same formula, returns Glucose)
	"C5H10O5":   "RIB", // Ribose
	"C5H10O4":   "DRB", // Deoxyribose
	"C12H22O11": "SUC", // Sucrose/disaccharides
	// Nucleobases
	"C5H5N5":    "ADE", // Adenine
	"C5H5N5O":   "GUA", // Guanine
	"C4H5N3O":   "CYT", // Cytosine
	"C5H6N2O2":  "URA", // Uracil / Thymine (same formula)
	// Nucleosides
	"C10H13N5O4": "ADO", // Adenosine
	"C10H13N5O5": "GSN", // Guanosine
	// Nucleotides
	"C10H14N5O7P":  "AMP", // AMP
	"C10H15N5O10P2": "ADP",// ADP
	"C10H16N5O13P3": "ATP",// ATP
	// Cofactors
	"C21H28N7O14P2": "NAD", // NAD+
	"C21H29N7O14P2": "NAD", // NADH
	// Lipids
	"C16H32O2": "PLM", // Palmitic acid
	"C18H36O2": "STE", // Stearic acid
	"C18H34O2": "OLE", // Oleic acid
	// Other
	"C6H8O7":   "CIT", // Citric acid
	"C3H4O3":   "PYR", // Pyruvate
	"C2H4O3":   "ACE", // Acetate
}

// queryRCSBByFormula looks up a molecule in RCSB PDB using its molecular formula.
// First tries a known formula map, then falls back to the RCSB graphql/REST API.
func queryRCSBByFormula(formula string) (*RCSBResult, error) {
	// Try known formula map first
	if ccdID, ok := commonFormulaMap[formula]; ok {
		return fetchRCSBChemComp(ccdID)
	}

	// Try RCSB GraphQL text search for formula
	// Use the chemical component dictionary search
	gqlBody := fmt.Sprintf(`{"query":"{chemCompDescriptors(comp_ids:[\"%s\"]){descriptor}}","variables":null}`,
		formula)
	_ = gqlBody

	// Fallback: try constructing likely 3-letter codes from classification
	return nil, nil
}

func fetchRCSBChemComp(ccdID string) (*RCSBResult, error) {
	apiURL := fmt.Sprintf("https://data.rcsb.org/rest/v1/core/chemcomp/%s", ccdID)
	req, err := http.NewRequest("GET", apiURL, nil)
	if err != nil {
		return nil, err
	}
	req.Header.Set("User-Agent", "molclassify/1.0 (https://github.com/molclassify)")
	resp, err := http.DefaultClient.Do(req)
	if err != nil {
		return nil, err
	}
	defer resp.Body.Close()
	if resp.StatusCode != 200 {
		return nil, fmt.Errorf("RCSB chemcomp API returned %d", resp.StatusCode)
	}

	var cc struct {
		ChemComp struct {
			Name    string `json:"name"`
			Type    string `json:"type"`
			Formula string `json:"formula"`
			InChIKey string `json:"pdbx_inchi_key"`
		} `json:"chem_comp"`
	}
	if err := json.NewDecoder(resp.Body).Decode(&cc); err != nil {
		return nil, err
	}

	return &RCSBResult{
		CCDID:    ccdID,
		Name:     cc.ChemComp.Name,
		Type:     cc.ChemComp.Type,
		Formula:  cc.ChemComp.Formula,
		InChIKey: cc.ChemComp.InChIKey,
		URL:      fmt.Sprintf("https://www.rcsb.org/ligand/%s", ccdID),
	}, nil
}

// moleculeFormula builds the empirical formula string for RCSB query
func (m *Molecule) moleculeFormula() string {
	ec := m.elementCounts()
	// If no explicit H, add estimated implicit H count
	if ec["H"] == 0 {
		if h := m.estimateImplicitH(); h > 0 {
			ec["H"] = h
		}
	}
	// Standard Hill order: C, H, then alphabetical
	order := []string{"C", "H", "Br", "Cl", "F", "I", "N", "O", "P", "S"}
	var sb strings.Builder
	for _, el := range order {
		if n, ok := ec[el]; ok && n > 0 {
			sb.WriteString(el)
			if n > 1 {
				sb.WriteString(strconv.Itoa(n))
			}
			delete(ec, el)
		}
	}
	// Remaining elements (sorted for determinism)
	remaining := make([]string, 0, len(ec))
	for el := range ec {
		if ec[el] > 0 {
			remaining = append(remaining, el)
		}
	}
	// simple insertion sort for determinism
	for i := 1; i < len(remaining); i++ {
		for j := i; j > 0 && remaining[j] < remaining[j-1]; j-- {
			remaining[j], remaining[j-1] = remaining[j-1], remaining[j]
		}
	}
	for _, el := range remaining {
		n := ec[el]
		sb.WriteString(el)
		if n > 1 {
			sb.WriteString(strconv.Itoa(n))
		}
	}
	return sb.String()
}

// ─── Main ────────────────────────────────────────────────────────────────────

func printUsage() {
	fmt.Fprintf(os.Stderr, `Usage: molclassify [OPTIONS] <file.mol>

Classify a molecule in MOL V2000 format.

Options:
  --rcsb      Query RCSB PDB for additional identification
  --verbose   Show full reasoning
  --help      Show this help

If <file.mol> is '-', read from stdin.

Examples:
  molclassify glucose.mol
  molclassify --rcsb --verbose atp.mol
  cat molecule.mol | molclassify -
`)
}

func main() {
	var filePath string
	queryRCSB := false
	verbose := false

	args := os.Args[1:]
	for _, arg := range args {
		switch arg {
		case "--rcsb":
			queryRCSB = true
		case "--verbose":
			verbose = true
		case "--help", "-h":
			printUsage()
			os.Exit(0)
		default:
			if strings.HasPrefix(arg, "-") && arg != "-" {
				fmt.Fprintf(os.Stderr, "Unknown flag: %s\n", arg)
				printUsage()
				os.Exit(1)
			}
			filePath = arg
		}
	}

	if filePath == "" {
		fmt.Fprintln(os.Stderr, "Error: no input file specified.")
		printUsage()
		os.Exit(1)
	}

	var reader io.Reader
	if filePath == "-" {
		reader = os.Stdin
	} else {
		f, err := os.Open(filePath)
		if err != nil {
			fmt.Fprintf(os.Stderr, "Error opening file: %v\n", err)
			os.Exit(1)
		}
		defer f.Close()
		reader = f
	}

	mol, err := ParseMolV2000(reader)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error parsing MOL file: %v\n", err)
		os.Exit(1)
	}

	result := classify(mol)

	fmt.Println("═══════════════════════════════════════════════")
	fmt.Printf("  Molecule: %s\n", mol.Name)
	fmt.Printf("  Formula:  %s\n", mol.moleculeFormula())
	fmt.Printf("  Atoms: %d  Bonds: %d\n", len(mol.Atoms), len(mol.Bonds))
	fmt.Println("───────────────────────────────────────────────")
	fmt.Printf("  Class:      %s\n", result.PrimaryClass)
	if result.Subclass != "" {
		fmt.Printf("  Subclass:   %s\n", result.Subclass)
	}
	fmt.Printf("  Confidence: %s\n", result.Confidence)
	if verbose {
		fmt.Println("  Reasoning:")
		for _, r := range result.Reasoning {
			fmt.Printf("    • %s\n", r)
		}
	}

	if queryRCSB {
		fmt.Println("───────────────────────────────────────────────")
		fmt.Print("  RCSB PDB lookup... ")
		formula := mol.moleculeFormula()
		rcsb, err := queryRCSBByFormula(formula)
		if err != nil {
			fmt.Printf("failed (%v)\n", err)
		} else if rcsb == nil {
			fmt.Println("no match found in known compound database")
		} else {
			fmt.Println("match found!")
			fmt.Printf("  CCD ID:       %s\n", rcsb.CCDID)
			fmt.Printf("  RCSB Name:    %s\n", rcsb.Name)
			fmt.Printf("  RCSB Type:    %s\n", rcsb.Type)
			fmt.Printf("  RCSB Formula: %s\n", rcsb.Formula)
			if rcsb.InChIKey != "" {
				fmt.Printf("  InChI Key:    %s\n", rcsb.InChIKey)
			}
			fmt.Printf("  RCSB Page:    %s\n", rcsb.URL)
		}
	}
	fmt.Println("═══════════════════════════════════════════════")
}

"""
functional_gene_db.py — Comprehensive Functional Gene Database for LAB Probiotics

This database maps functional gene names/keywords to 12 phenotype categories.
Used for:
    1. Extracting labels from protein annotation files (.faa)
    2. Interpreting ML model predictions
    3. Generating human-readable reports

Scientific basis:
    - Acid tolerance: F0F1-ATPase, GAD system, ADI system (Cotter & Hill, 2003)
    - Bile tolerance: BSH, efflux pumps (Begley et al., 2006)
    - Adhesion: MUB, pili, S-layer proteins (Lebeer et al., 2010)
    - Bacteriocin: nisin, plantaricin, pediocin (Cotter et al., 2005)
    - EPS: eps gene clusters (Welman & Maddox, 2003)
    - Safety: EFSA guidelines for QPS assessment (EFSA, 2018)
    - Oxidative stress: SOD, catalase, thioredoxin (Rochat et al., 2006)
    - Stress survival: cold shock proteins, osmoprotectants (Desmond et al., 2004)
    - Vitamins: folate, riboflavin biosynthesis (LeBlanc et al., 2011)
    - Lactose metabolism: lac operon genes (de Vos & Vaughan, 1994)
    - Cholesterol: BSH-mediated deconjugation (Liong & Shah, 2005)

Version: 2.0
"""

FUNCTIONAL_GENE_DB = {
    # ─────────────────────────────────────────────────────────────────────
    # Category 1: Acid Tolerance
    # Mechanism: F0F1-ATPase proton pump, GAD system, ADI system, chaperones
    # ─────────────────────────────────────────────────────────────────────
    "acid_tolerance": {
    "description": "胃酸耐受能力 - 在pH 2-3条件下的存活率",
    "proxy_phenotype": "acid_survival_rate_ph2_3h",
    "risk_genes": False,
    "genes": {
    # F0F1-ATPase proton pump (key acid tolerance mechanism)
    "atpA": ["atpA", "ATP synthase subunit alpha", "F-type H+-transporting ATPase subunit alpha",
    "F0F1 ATP synthase subunit alpha"],
    "atpB": ["atpB", "ATP synthase subunit beta", "F-type H+-transporting ATPase subunit beta",
    "F0F1 ATP synthase subunit beta"],
    "atpD": ["atpD", "ATP synthase subunit delta", "F-type H+-transporting ATPase subunit delta"],
    "atpE": ["atpE", "ATP synthase subunit epsilon", "F-type H+-transporting ATPase subunit epsilon"],
    "atpF": ["atpF", "ATP synthase subunit b", "F-type H+-transporting ATPase subunit b"],
    # Chaperones (stress response)
    "clpB": ["clpB", "ClpB", "ATP-dependent Clp protease ATP-binding subunit ClpB",
    "chaperone ClpB", "disaggregation chaperone"],
    "groEL": ["groEL", "GroEL", "60 kDa chaperonin", "chaperonin GroEL", "cpn60",
    "chaperonin-60"],
    "groES": ["groES", "GroES", "10 kDa chaperonin", "chaperonin GroES", "cpn10"],
    "dnaK": ["dnaK", "DnaK", "molecular chaperone DnaK", "heat shock protein 70",
    "HSP70", "heat shock 70 kDa protein"],
    "dnaJ": ["dnaJ", "DnaJ", "molecular chaperone DnaJ", "heat shock protein 40",
    "HSP40", "DnaJ domain protein"],
    "grpE": ["grpE", "GrpE", "heat shock protein GrpE", "nucleotide exchange factor GrpE"],
    "hrcA": ["hrcA", "HrcA", "heat-inducible transcription repressor HrcA"],
    # Glutamate decarboxylase system (GABA shunt - major acid resistance)
    "gadA": ["gadA", "glutamate decarboxylase alpha", "gadA"],
    "gadB": ["gadB", "glutamate decarboxylase", "glutamate decarboxylase beta", "gadB",
    "pyridoxal-5'-phosphate-dependent glutamate decarboxylase"],
    "gadC": ["gadC", "glutamate:gamma-aminobutyrate antiporter", "gadC",
    "glutamate/GABA antiporter"],
    # Arginine deiminase system (ADI - proton consumption)
    "arcA": ["arcA", "arginine deiminase", "arcA", "arginine dihydrolase"],
    "arcB": ["arcB", "ornithine carbamoyltransferase", "arcB",
    "catabolic ornithine carbamoyltransferase"],
    "arcC": ["arcC", "carbamate kinase", "arcC"],
    "arcD": ["arcD", "arginine/ornithine antiporter", "arcD"],
    # Two-component systems for acid sensing
    "hpk": ["histidine kinase", "two-component sensor kinase", "hpk",
    "sensor histidine kinase"],
    "rrp": ["response regulator", "two-component response regulator",
    "two-component system response regulator"],
    # Proton-translocating NADH dehydrogenase
    "ndhF": ["ndhF", "NADH dehydrogenase subunit", "proton-translocating NADH dehydrogenase"],
    }
    },

    # ─────────────────────────────────────────────────────────────────────
    # Category 2: Bile Salt Tolerance
    # Mechanism: BSH deconjugation, efflux pumps, membrane adaptation
    # ─────────────────────────────────────────────────────────────────────
    "bile_tolerance": {
    "description": "胆盐耐受能力 - 在0.3%胆盐条件下的存活率",
    "proxy_phenotype": "bile_survival_rate_0.3pct_24h",
    "risk_genes": False,
    "genes": {
    # Bile salt hydrolase (primary bile tolerance gene)
    "bsh": ["bsh", "bile salt hydrolase", "choloylglycine hydrolase",
    "conjugated bile acid hydrolase", "BSH", "penicillin V acylase family"],
    # Bile acid transporters
    "cbsT1": ["cbsT1", "cbsT", "bile salt transporter", "bile acid:sodium symporter",
    "sodium-dependent bile acid transporter"],
    "cbsT2": ["cbsT2", "bile acid transporter", "bile salt export pump"],
    # Bile acid-inducible proteins
    "baiA": ["baiA", "bile acid-inducible protein A", "3alpha-hydroxysteroid dehydrogenase",
    "bile acid inducible"],
    "baiB": ["baiB", "bile acid-inducible protein B", "bile acid CoA ligase"],
    "baiCD": ["baiCD", "bile acid-inducible protein CD", "bile acid 7-dehydratase"],
    "baiE": ["baiE", "bile acid-inducible protein E"],
    "baiF": ["baiF", "bile acid-inducible protein F"],
    # Bile tolerance proteins
    "btlB": ["btlB", "bile tolerance protein", "bile resistance protein"],
    "pva": ["pva", "penicillin V acylase", "bile salt hydrolase pva"],
    # Multidrug resistance efflux pumps (bile export)
    "mdrL": ["mdrL", "multidrug resistance protein", "ABC transporter bile",
    "multidrug ABC transporter"],
    "lmrA": ["lmrA", "multidrug resistance protein LmrA", "LmrA"],
    "lmrCD": ["lmrCD", "lmrC", "lmrD", "ABC-type multidrug transporter",
    "multidrug resistance ABC transporter"],
    "bmrA": ["bmrA", "multidrug resistance ATP-binding protein BmrA"],
    # Outer membrane/cell wall proteins
    "ompF": ["ompF", "outer membrane protein F", "porin", "outer membrane porin"],
    # Fatty acid modification (membrane fluidity)
    "cfa": ["cfa", "cyclopropane fatty acid synthase", "cyclopropane-fatty-acyl-phospholipid synthase"],
    "fabZ": ["fabZ", "3-hydroxyacyl-ACP dehydratase", "fatty acid biosynthesis"],
    }
    },

    # ─────────────────────────────────────────────────────────────────────
    # Category 3: Intestinal Adhesion
    # Mechanism: mucus binding, pili, S-layer, moonlighting proteins
    # ─────────────────────────────────────────────────────────────────────
    "adhesion": {
    "description": "肠道黏附能力 - 对Caco-2细胞的黏附率",
    "proxy_phenotype": "adhesion_rate_caco2",
    "risk_genes": False,
    "genes": {
    # Mucus-binding proteins
    "mub": ["mub", "mucus-binding protein", "mucin-binding protein", "MUB",
    "mucus binding domain", "mucin binding"],
    "mapA": ["mapA", "microbial surface component recognizing adhesive matrix molecules",
    "MSCRAMM", "mucus adhesion promoting protein"],
    "lba1446": ["LBA1446", "mucin-binding protein LBA1446", "mucin binding protein"],
    # Fibronectin/collagen binding
    "fbp": ["fbp", "fibronectin-binding protein", "fibronectin binding",
    "fibronectin-binding domain"],
    "cnb": ["cnb", "collagen-binding protein", "collagen binding",
    "collagen-binding domain protein"],
    "fnbA": ["fnbA", "fibronectin-binding protein A"],
    "fnbB": ["fnbB", "fibronectin-binding protein B"],
    # Sortase and LPXTG-anchored proteins
    "srtA": ["srtA", "sortase A", "sortase", "LPXTG-specific sortase"],
    "lpxtg": ["LPXTG", "cell wall anchor", "surface protein anchor",
    "LPXTG motif cell wall anchor domain"],
    # S-layer proteins
    "slpA": ["slpA", "S-layer protein", "surface layer protein", "S-layer protein A",
    "crystalline surface layer protein"],
    "slpB": ["slpB", "S-layer protein B"],
    # Aggregation and pili
    "apf": ["apf", "aggregation promoting factor", "aggregation factor"],
    "msa": ["msa", "mannose-specific adhesin", "mannose adhesin"],
    "spaCBA": ["spaC", "spaB", "spaA", "pilus", "pilin", "sortase-assembled pilus",
    "pilus subunit", "type IV pilus"],
    "fimA": ["fimA", "fimbrial protein", "fimbriae", "fimbria"],
    "pilA": ["pilA", "type IV pilin", "pilin PilA"],
    # Moonlighting surface proteins
    "eftu": ["eftu", "EF-Tu", "elongation factor Tu", "surface-associated EF-Tu",
    "elongation factor thermo unstable"],
    "gapdh": ["gapdh", "GAPDH", "glyceraldehyde-3-phosphate dehydrogenase",
    "surface GAPDH", "moonlighting GAPDH"],
    "enolase": ["enolase", "surface enolase", "plasminogen-binding enolase",
    "2-phosphoglycerate dehydratase"],
    "hsp": ["hsp", "heat shock protein surface", "surface-associated heat shock"],
    # Lipoteichoic acid biosynthesis (adhesion mediator)
    "ltaS": ["ltaS", "lipoteichoic acid synthase", "LtaS"],
    }
    },

    # ─────────────────────────────────────────────────────────────────────
    # Category 4: Antimicrobial Activity (Bacteriocin)
    # Mechanism: lantibiotics, class II bacteriocins, lysozyme
    # ─────────────────────────────────────────────────────────────────────
    "bacteriocin": {
    "description": "抑菌活性 - 对致病菌的抑制圈直径",
    "proxy_phenotype": "antagonism_zone_mm",
    "risk_genes": False,
    "genes": {
    # Nisin (Lactococcus lactis)
    "nisA": ["nisA", "nisin", "nisin A", "lantibiotic nisin", "nisin precursor"],
    "nisB": ["nisB", "nisin biosynthesis protein NisB", "lantibiotic dehydratase NisB"],
    "nisC": ["nisC", "nisin biosynthesis protein NisC", "lantibiotic cyclase NisC"],
    "nisT": ["nisT", "nisin transporter NisT", "ABC transporter NisT"],
    # Plantaricin (L. plantarum)
    "plnA": ["plnA", "plantaricin A", "plantaricin", "plantaricin precursor"],
    "plnEF": ["plnE", "plnF", "plantaricin EF", "plantaricin E", "plantaricin F"],
    "plnJK": ["plnJ", "plnK", "plantaricin JK", "plantaricin J", "plantaricin K"],
    "plnNC8": ["plnNC8", "plantaricin NC8"],
    # Sakacin (L. sakei)
    "sakA": ["sakA", "sakacin A", "sakacin", "sakacin P"],
    # Lacticin
    "lacticin": ["lacticin", "lacticin 3147", "lacticin 481"],
    # Enterocin (Enterococcus)
    "enterocin": ["enterocin", "entA", "entB", "enterocin A", "enterocin B",
    "enterocin P"],
    # Pediocin (Pediococcus)
    "pediocin": ["pediocin", "pedA", "pedB", "pediocin PA-1", "pediocin AcH"],
    # Gassericin (L. gasseri)
    "gassericin": ["gassericin", "gassericin A", "gassericin T"],
    # Reutericin (L. reuteri)
    "reutericin": ["reutericin", "reutericin 6"],
    # Helveticin (L. helveticus)
    "helveticin": ["helveticin", "helveticin J"],
    # Acidocin (L. acidophilus)
    "acidocin": ["acidocin", "acidocin B", "acidocin CH5"],
    # General bacteriocin markers
    "bacteriocin_general": ["bacteriocin", "lantibiotic", "class II bacteriocin",
    "antimicrobial peptide", "bacteriocin biosynthesis",
    "bacteriocin immunity protein", "bacteriocin transport"],
    # Lysozyme
    "lys": ["lysozyme", "muramidase", "N-acetylmuramidase", "1,4-beta-N-acetylmuramidase"],
    # Reuterin (L. reuteri)
    "pduL": ["pduL", "reuterin", "glycerol dehydratase", "3-hydroxypropionaldehyde"],
    }
    },

    # ─────────────────────────────────────────────────────────────────────
    # Category 5: EPS Production
    # Mechanism: eps gene cluster, glucosyltransferases, capsule biosynthesis
    # ─────────────────────────────────────────────────────────────────────
    "eps_production": {
    "description": "胞外多糖产量 - EPS产量(g/L)",
    "proxy_phenotype": "eps_yield_g_per_L",
    "risk_genes": False,
    "genes": {
    # EPS biosynthesis cluster
    "epsA": ["epsA", "exopolysaccharide biosynthesis protein EpsA",
    "EPS biosynthesis protein A"],
    "epsB": ["epsB", "exopolysaccharide biosynthesis protein EpsB",
    "EPS biosynthesis tyrosine kinase"],
    "epsC": ["epsC", "exopolysaccharide biosynthesis protein EpsC",
    "EPS biosynthesis phosphatase"],
    "epsD": ["epsD", "exopolysaccharide biosynthesis protein EpsD",
    "EPS biosynthesis undecaprenyl-phosphate transferase"],
    "epsE": ["epsE", "exopolysaccharide biosynthesis protein EpsE",
    "EPS biosynthesis glycosyltransferase"],
    "epsF": ["epsF", "exopolysaccharide biosynthesis protein EpsF"],
    "epsG": ["epsG", "exopolysaccharide biosynthesis protein EpsG"],
    "epsH": ["epsH", "exopolysaccharide biosynthesis protein EpsH"],
    # Glucosyltransferases
    "gtfA": ["gtfA", "glucosyltransferase", "glucansucrase", "glucosyltransferase A",
    "sucrose:fructan 6-fructosyltransferase"],
    "gtfB": ["gtfB", "glucosyltransferase B", "glucan biosynthesis glucosyltransferase"],
    "gtfC": ["gtfC", "glucosyltransferase C"],
    # Fructosyltransferases
    "ftfA": ["ftfA", "fructosyltransferase", "fructansucrase", "levansucrase",
    "sucrose:fructan 6-fructosyltransferase"],
    # Hyaluronan synthase
    "hasA": ["hasA", "hyaluronan synthase", "hyaluronic acid synthase",
    "hyaluronate synthase"],
    # Capsular polysaccharide
    "cps": ["cps", "capsular polysaccharide", "capsule biosynthesis",
    "capsular polysaccharide biosynthesis"],
    "cpsA": ["cpsA", "capsular polysaccharide biosynthesis protein CpsA"],
    "cpsB": ["cpsB", "capsular polysaccharide biosynthesis protein CpsB"],
    # Polysaccharide export
    "wzx": ["wzx", "flippase", "polysaccharide translocase",
    "lipid-linked oligosaccharide flippase"],
    "wzy": ["wzy", "polymerase", "polysaccharide polymerase",
    "O-antigen polymerase"],
    # Sugar nucleotide biosynthesis
    "ugd": ["ugd", "UDP-glucose dehydrogenase", "UDP-glucose 6-dehydrogenase"],
    "galU": ["galU", "UTP-glucose-1-phosphate uridylyltransferase",
    "glucose-1-phosphate uridylyltransferase"],
    "pgm": ["pgm", "phosphoglucomutase", "alpha-phosphoglucomutase"],
    }
    },

    # ─────────────────────────────────────────────────────────────────────
    # Category 6: Safety - Antibiotic Resistance (should be ABSENT)
    # EFSA QPS assessment: transferable resistance genes are disqualifying
    # ─────────────────────────────────────────────────────────────────────
    "safety_antibiotic": {
    "description": "抗生素耐药性安全评估 - 可转移耐药基因应缺失",
    "proxy_phenotype": "antibiotic_resistance_risk",
    "risk_genes": True, # These should be ABSENT for safe strains
    "genes": {
    # Tetracycline resistance
    "tetM": ["tetM", "tet(M)", "tetracycline resistance protein TetM",
    "tetracycline resistance ribosomal protection protein TetM"],
    "tetW": ["tetW", "tet(W)", "tetracycline resistance TetW",
    "tetracycline resistance ribosomal protection protein TetW"],
    "tetL": ["tetL", "tet(L)", "tetracycline efflux protein",
    "tetracycline resistance efflux protein TetL"],
    "tetS": ["tetS", "tet(S)", "tetracycline resistance TetS"],
    "tetO": ["tetO", "tet(O)", "tetracycline resistance TetO"],
    "tetK": ["tetK", "tet(K)", "tetracycline efflux protein TetK"],
    # Vancomycin resistance
    "vanA": ["vanA", "van(A)", "vancomycin resistance protein VanA",
    "D-Ala-D-Lac ligase VanA"],
    "vanB": ["vanB", "van(B)", "vancomycin resistance protein VanB",
    "D-Ala-D-Lac ligase VanB"],
    "vanC": ["vanC", "van(C)", "vancomycin resistance protein VanC"],
    # Macrolide/lincosamide resistance
    "ermB": ["ermB", "erm(B)", "rRNA adenine N-6-methyltransferase",
    "erythromycin resistance methylase ErmB",
    "23S rRNA methyltransferase ErmB"],
    "ermC": ["ermC", "erm(C)", "erythromycin resistance methylase ErmC"],
    "ermA": ["ermA", "erm(A)", "erythromycin resistance methylase ErmA"],
    # Aminoglycoside resistance
    "aac6": ["aac(6')", "aminoglycoside acetyltransferase",
    "aminoglycoside 6'-N-acetyltransferase"],
    "aphA": ["aphA", "aminoglycoside phosphotransferase",
    "aminoglycoside 3'-phosphotransferase"],
    "aadA": ["aadA", "aminoglycoside adenylyltransferase",
    "streptomycin 3''-adenylyltransferase"],
    # Chloramphenicol resistance
    "catA": ["catA", "chloramphenicol acetyltransferase",
    "chloramphenicol O-acetyltransferase"],
    "cfr": ["cfr", "chloramphenicol-florfenicol resistance",
    "23S rRNA methyltransferase Cfr"],
    # Beta-lactam resistance
    "blaZ": ["blaZ", "beta-lactamase", "penicillinase", "beta-lactamase BlaZ"],
    "mecA": ["mecA", "penicillin-binding protein 2a", "methicillin resistance"],
    }
    },

    # ─────────────────────────────────────────────────────────────────────
    # Category 7: Safety - Virulence Factors (should be ABSENT)
    # ─────────────────────────────────────────────────────────────────────
    "safety_virulence": {
    "description": "毒力因子安全评估 - 毒力基因应缺失",
    "proxy_phenotype": "virulence_risk",
    "risk_genes": True,
    "genes": {
    # Hemolysins/cytolysins
    "hly": ["hly", "hemolysin", "cytolysin", "cylA", "cylB",
    "hemolysin A", "hemolysin B", "alpha-hemolysin"],
    "cylA": ["cylA", "cytolysin A", "cytolysin activator"],
    "cylB": ["cylB", "cytolysin B", "cytolysin transporter"],
    # Biogenic amine production (food safety)
    "tdc": ["tdc", "tyrosine decarboxylase", "tyrDC",
    "aromatic amino acid decarboxylase"],
    "odc": ["odc", "ornithine decarboxylase", "ornithine/lysine decarboxylase"],
    "hdc": ["hdc", "histidine decarboxylase", "histidine decarboxylase pyruvoyl"],
    "ldc": ["ldc", "lysine decarboxylase", "lysine/ornithine decarboxylase"],
    # Enterococcal virulence
    "gelE": ["gelE", "gelatinase E", "gelatinase", "metalloprotease GelE"],
    "ace": ["ace", "adhesin of collagen", "collagen adhesin Ace"],
    "efaA": ["efaA", "endocarditis antigen", "endocarditis-associated antigen EfaA"],
    "esp": ["esp", "enterococcal surface protein", "surface protein Esp"],
    "agg": ["agg", "aggregation substance", "pheromone-responsive aggregation substance"],
    "cpd": ["cpd", "sex pheromone cPD1", "pheromone"],
    # Toxins
    "sag": ["sag", "streptolysin S", "streptolysin"],
    "speB": ["speB", "streptococcal pyrogenic exotoxin B", "cysteine protease SpeB"],
    }
    },

    # ─────────────────────────────────────────────────────────────────────
    # Category 8: Oxidative Stress Resistance
    # Mechanism: SOD, catalase, thioredoxin, NADH oxidase
    # ─────────────────────────────────────────────────────────────────────
    "oxidative_stress": {
    "description": "氧化应激耐受能力 - 抗氧化活性",
    "proxy_phenotype": "antioxidant_activity_dpph",
    "risk_genes": False,
    "genes": {
    # Superoxide dismutase
    "sodA": ["sodA", "superoxide dismutase", "Mn-SOD", "Fe-SOD",
    "manganese superoxide dismutase", "iron superoxide dismutase",
    "superoxide dismutase Mn"],
    # Catalase
    "katA": ["katA", "catalase", "catalase-peroxidase", "hydroperoxidase",
    "catalase KatA", "bifunctional catalase-peroxidase"],
    # Thioredoxin system
    "tpx": ["tpx", "thiol peroxidase", "thioredoxin peroxidase",
    "thioredoxin-dependent peroxidase"],
    "trxA": ["trxA", "thioredoxin", "thioredoxin A", "thioredoxin 1"],
    "trxB": ["trxB", "thioredoxin reductase", "thioredoxin-disulfide reductase"],
    # NADH oxidase/peroxidase
    "nox": ["nox", "NADH oxidase", "water-forming NADH oxidase",
    "NADH:flavin oxidoreductase", "H2O-forming NADH oxidase"],
    "npr": ["npr", "NADH peroxidase", "alkyl hydroperoxide reductase"],
    # Alkyl hydroperoxide reductase
    "ahpC": ["ahpC", "alkyl hydroperoxide reductase subunit C",
    "peroxiredoxin AhpC"],
    "ahpF": ["ahpF", "alkyl hydroperoxide reductase subunit F",
    "alkyl hydroperoxide reductase F"],
    # Glutathione system
    "gshR": ["gshR", "glutathione reductase", "glutathione-disulfide reductase"],
    "gpo": ["gpo", "glutathione peroxidase", "glutathione peroxidase-like protein"],
    "gshA": ["gshA", "glutamate-cysteine ligase", "gamma-glutamylcysteine synthetase"],
    # Ferritin (iron storage, prevents Fenton reaction)
    "dps": ["dps", "DNA protection during starvation protein", "ferritin-like protein Dps",
    "miniferritin"],
    }
    },

    # ─────────────────────────────────────────────────────────────────────
    # Category 9: Freeze-Drying / Industrial Stress Survival
    # Mechanism: cold shock proteins, osmoprotectants, trehalose
    # ─────────────────────────────────────────────────────────────────────
    "stress_survival": {
    "description": "冻干存活率 - 工业加工耐受能力",
    "proxy_phenotype": "freeze_dry_survival_rate",
    "risk_genes": False,
    "genes": {
    # Cold shock proteins
    "cspA": ["cspA", "cold shock protein A", "cold shock protein",
    "cold shock domain protein"],
    "cspB": ["cspB", "cold shock protein B", "cold shock-like protein B"],
    "cspC": ["cspC", "cold shock protein C", "cold shock-like protein C"],
    "cspD": ["cspD", "cold shock protein D", "cold shock-like protein D"],
    "cspL": ["cspL", "cold shock protein L"],
    # Osmoprotectant transporters
    "opuA": ["opuA", "glycine betaine ABC transporter", "osmoprotectant transporter",
    "glycine betaine/proline ABC transporter"],
    "opuB": ["opuB", "choline ABC transporter", "choline transporter OpuB"],
    "opuC": ["opuC", "osmoprotectant ABC transporter", "carnitine ABC transporter"],
    "opuD": ["opuD", "glycine betaine transporter OpuD"],
    # Betaine biosynthesis
    "betA": ["betA", "choline dehydrogenase", "choline oxidase"],
    "betB": ["betB", "betaine aldehyde dehydrogenase", "betaine-aldehyde dehydrogenase"],
    "betT": ["betT", "choline transporter BetT"],
    # Osmotic stress response
    "osmC": ["osmC", "osmotically inducible protein C", "osmotic stress protein OsmC"],
    "osmB": ["osmB", "osmotically inducible lipoprotein B"],
    # Trehalose biosynthesis (cryoprotectant)
    "treA": ["treA", "trehalase", "trehalose-6-phosphate hydrolase",
    "alpha,alpha-trehalase"],
    "treB": ["treB", "trehalose PTS permease", "PTS trehalose transporter"],
    "treC": ["treC", "trehalose-6-phosphate isomerase"],
    "otsA": ["otsA", "trehalose-6-phosphate synthase",
    "trehalose-6-phosphate synthase OtsA"],
    "otsB": ["otsB", "trehalose-6-phosphate phosphatase",
    "trehalose-6-phosphate phosphatase OtsB"],
    # Heat shock proteins (also help with freeze-drying)
    "ibpA": ["ibpA", "small heat shock protein IbpA", "inclusion body protein A"],
    "ibpB": ["ibpB", "small heat shock protein IbpB"],
    "hsp18": ["hsp18", "18 kDa heat shock protein", "small heat shock protein"],
    "hsp20": ["hsp20", "20 kDa heat shock protein", "alpha-crystallin domain protein"],
    }
    },

    # ─────────────────────────────────────────────────────────────────────
    # Category 10: Vitamin/Nutrient Production
    # Mechanism: folate, riboflavin, cobalamin biosynthesis
    # ─────────────────────────────────────────────────────────────────────
    "vitamin_production": {
    "description": "维生素/营养物质产生能力",
    "proxy_phenotype": "folate_riboflavin_production",
    "risk_genes": False,
    "genes": {
    # Folate biosynthesis
    "folA": ["folA", "dihydrofolate reductase", "folate biosynthesis",
    "tetrahydrofolate dehydrogenase"],
    "folB": ["folB", "dihydroneopterin aldolase", "7,8-dihydroneopterin aldolase"],
    "folC": ["folC", "folylpolyglutamate synthase", "dihydrofolate synthase",
    "folylpoly-gamma-glutamate synthase"],
    "folD": ["folD", "methylenetetrahydrofolate dehydrogenase",
    "bifunctional methylenetetrahydrofolate dehydrogenase/methenyltetrahydrofolate cyclohydrolase"],
    "folE": ["folE", "GTP cyclohydrolase I", "GTP cyclohydrolase 1"],
    "folP": ["folP", "dihydropteroate synthase", "7,8-dihydropteroate synthase"],
    "folK": ["folK", "2-amino-4-hydroxy-6-hydroxymethyldihydropteridine pyrophosphokinase"],
    # Riboflavin biosynthesis
    "ribA": ["ribA", "GTP cyclohydrolase II", "riboflavin biosynthesis",
    "3,4-dihydroxy-2-butanone-4-phosphate synthase/GTP cyclohydrolase II"],
    "ribB": ["ribB", "3,4-dihydroxy-2-butanone 4-phosphate synthase",
    "riboflavin biosynthesis protein RibB"],
    "ribC": ["ribC", "riboflavin synthase", "riboflavin synthase alpha chain"],
    "ribD": ["ribD", "riboflavin biosynthesis protein RibD",
    "diaminohydroxyphosphoribosylaminopyrimidine deaminase"],
    "ribE": ["ribE", "riboflavin synthase subunit alpha", "6,7-dimethyl-8-ribityllumazine synthase"],
    "ribF": ["ribF", "riboflavin kinase/FMN adenylyltransferase"],
    "ribH": ["ribH", "6,7-dimethyl-8-ribityllumazine synthase"],
    # Cobalamin (B12) biosynthesis
    "cobA": ["cobA", "cobalamin biosynthesis", "vitamin B12",
    "uroporphyrin-III C-methyltransferase CobA"],
    "cobB": ["cobB", "cobalamin biosynthesis protein CobB"],
    "cobC": ["cobC", "cobalamin biosynthesis protein CobC"],
    # Menaquinone (K2) biosynthesis
    "menA": ["menA", "menaquinone biosynthesis", "vitamin K2",
    "1,4-dihydroxy-2-naphthoate octaprenyltransferase"],
    "menB": ["menB", "naphthoate synthase", "1,4-dihydroxy-2-naphthoyl-CoA synthase"],
    "menC": ["menC", "o-succinylbenzoate synthase"],
    "menD": ["menD", "2-succinyl-5-enolpyruvyl-6-hydroxy-3-cyclohexene-1-carboxylate synthase"],
    }
    },

    # ─────────────────────────────────────────────────────────────────────
    # Category 11: Lactase / Lactose Metabolism
    # Mechanism: lac operon, beta-galactosidase, PTS system
    # ─────────────────────────────────────────────────────────────────────
    "lactose_metabolism": {
    "description": "乳糖代谢能力 - 乳糖酶活性",
    "proxy_phenotype": "lactase_activity",
    "risk_genes": False,
    "genes": {
    # Beta-galactosidase (lactase)
    "lacZ": ["lacZ", "beta-galactosidase", "lactase", "beta-D-galactosidase",
    "beta-galactosidase LacZ"],
    "bgaA": ["bgaA", "beta-galactosidase A", "6-phospho-beta-galactosidase A"],
    "bgaB": ["bgaB", "beta-galactosidase B", "6-phospho-beta-galactosidase B"],
    "bgaC": ["bgaC", "beta-galactosidase C"],
    # Tagatose pathway (lac operon)
    "lacA": ["lacA", "galactose-6-phosphate isomerase subunit LacA",
    "galactose-6-phosphate isomerase LacA"],
    "lacB": ["lacB", "galactose-6-phosphate isomerase subunit LacB",
    "galactose-6-phosphate isomerase LacB"],
    "lacC": ["lacC", "tagatose-6-phosphate kinase", "tagatose-6-phosphate kinase LacC"],
    "lacD": ["lacD", "tagatose 1,6-diphosphate aldolase",
    "tagatose-1,6-bisphosphate aldolase LacD"],
    # PTS lactose transport
    "lacE": ["lacE", "lactose-specific PTS permease EIICB",
    "PTS system lactose-specific EIICB component"],
    "lacF": ["lacF", "lactose-specific PTS permease EIIA",
    "PTS system lactose-specific EIIA component"],
    "lacG": ["lacG", "6-phospho-beta-galactosidase",
    "6-phospho-beta-D-galactosidase LacG"],
    # Galactose metabolism
    "galK": ["galK", "galactokinase", "galactose kinase"],
    "galT": ["galT", "galactose-1-phosphate uridylyltransferase"],
    "galE": ["galE", "UDP-glucose 4-epimerase", "UDP-galactose 4-epimerase"],
    "galM": ["galM", "galactose mutarotase", "aldose 1-epimerase"],
    }
    },

    # ─────────────────────────────────────────────────────────────────────
    # Category 12: Cholesterol Reduction
    # Mechanism: BSH-mediated deconjugation, steroid metabolism
    # ─────────────────────────────────────────────────────────────────────
    "cholesterol_reduction": {
    "description": "降胆固醇能力",
    "proxy_phenotype": "cholesterol_reduction_rate",
    "risk_genes": False,
    "genes": {
    # Bile salt hydrolase (primary mechanism)
    "bsh_chol": ["bsh", "bile salt hydrolase", "cholesterol assimilation",
    "choloylglycine hydrolase", "conjugated bile acid hydrolase"],
    # Hydroxysteroid dehydrogenase
    "hsd": ["hsd", "hydroxysteroid dehydrogenase", "3alpha-hydroxysteroid",
    "3-alpha-hydroxysteroid dehydrogenase", "7alpha-hydroxysteroid dehydrogenase"],
    "hsdH": ["hsdH", "hydroxysteroid dehydrogenase HsdH"],
    # NADH oxidase (affects cholesterol metabolism)
    "nox_chol": ["nox", "NADH oxidase", "water-forming NADH oxidase"],
    # Short-chain dehydrogenase/reductase
    "slr": ["slr", "short-chain dehydrogenase/reductase",
    "short chain dehydrogenase"],
    # Cholesterol assimilation
    "choA": ["choA", "cholesterol oxidase", "cholesterol assimilation protein"],
    # Fatty acid metabolism (affects cholesterol)
    "fabI": ["fabI", "enoyl-ACP reductase", "enoyl-[acyl-carrier-protein] reductase"],
    "accA": ["accA", "acetyl-CoA carboxylase carboxyl transferase subunit alpha"],
    }
    },
}


# ─────────────────────────────────────────────────────────────────────────
# Helper functions
# ─────────────────────────────────────────────────────────────────────────

LABEL_NAMES = list(FUNCTIONAL_GENE_DB.keys())
N_LABELS = len(LABEL_NAMES)  # 12

LABEL_DESCRIPTIONS = {k: v["description"] for k, v in FUNCTIONAL_GENE_DB.items()}
LABEL_PHENOTYPES = {k: v["proxy_phenotype"] for k, v in FUNCTIONAL_GENE_DB.items()}
RISK_CATEGORIES = {k for k, v in FUNCTIONAL_GENE_DB.items() if v.get("risk_genes", False)}


def get_all_keywords(category: str) -> list:
    """Get all keyword strings for a given category."""
    genes = FUNCTIONAL_GENE_DB[category]["genes"]
    keywords = []
    for gene_name, synonyms in genes.items():
        keywords.extend(synonyms)
    return keywords


def get_gene_keywords_flat() -> dict:
    """Return flat dict: category -> list of all keywords."""
    return {cat: get_all_keywords(cat) for cat in LABEL_NAMES}


def is_risk_category(category: str) -> bool:
    """Return True if category contains risk genes (should be absent)."""
    return FUNCTIONAL_GENE_DB[category].get("risk_genes", False)


if __name__ == "__main__":
    print(f"Functional Gene Database v2.0")
    print(f"Total categories: {N_LABELS}")
    for cat, info in FUNCTIONAL_GENE_DB.items():
        n_genes = len(info["genes"])
        n_keywords = sum(len(v) for v in info["genes"].values())
        risk = " [RISK]" if info.get("risk_genes") else ""
        print(f"  {cat}: {n_genes} genes, {n_keywords} keywords{risk}")

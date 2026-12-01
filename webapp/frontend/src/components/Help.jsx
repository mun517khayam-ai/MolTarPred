// Help / tutorial page. Reached from the "Help" link in the masthead
// (hash route #/help), so it needs no router dependency.

const EXAMPLE_SMILES = "CC(=O)Oc1ccccc1C(=O)O";

// In-page links scroll without touching the hash, which carries the route:
// letting them rewrite it to "#section" would drop the "#/help" route, so a
// reloaded or shared URL would open the prediction page instead.
function scrollToSection(e) {
  const href = e.currentTarget.getAttribute("href");
  if (!href || !href.startsWith("#") || href.startsWith("#/")) return;
  const el = document.querySelector(href);
  if (!el) return;
  e.preventDefault();
  el.scrollIntoView({ behavior: "smooth", block: "start" });
}

export default function Help() {
  return (
    <>
      <header className="masthead help-masthead">
        <div className="inner">
          <div className="masthead-top">
            <div className="brand">
              <img className="brand-icon" src="/logo.png" alt="MolTarPred logo" />
              <div className="wordmark">MolTarPred</div>
            </div>
            <nav className="masthead-nav">
              <a className="nav-link" href="#/">← Back to prediction</a>
            </nav>
          </div>
          <div>
            <h1 className="help-title">How to use MolTarPred</h1>
            <p>
              A short tutorial: what the tool does, how to run a query, how to read
              each results panel, and how to judge whether a prediction is worth
              following up.
            </p>
          </div>
        </div>
      </header>

      <main className="page help-page">
        <nav className="card help-toc" aria-label="On this page">
          <b>On this page</b>
          <ol>
            <li><a href="#what-it-does" onClick={scrollToSection}>What MolTarPred does</a></li>
            <li><a href="#run-a-query" onClick={scrollToSection}>Running a query</a></li>
            <li><a href="#reading-results" onClick={scrollToSection}>Reading the results</a></li>
            <li><a href="#reliability" onClick={scrollToSection}>Interpreting the reliability score</a></li>
            <li><a href="#transparency" onClick={scrollToSection}>Model transparency</a></li>
            <li><a href="#good-practice" onClick={scrollToSection}>Good practice &amp; limitations</a></li>
            <li><a href="#faq" onClick={scrollToSection}>Troubleshooting</a></li>
          </ol>
        </nav>

        <section className="card section sec-query" id="what-it-does">
          <div className="section-head"><h2>1 · What MolTarPred does</h2></div>
          <p>
            MolTarPred infers the protein targets of a small molecule by
            <b> ligand-based similarity searching</b>, which rests on the
            <b> molecular similarity principle</b>: structurally similar compounds
            tend to exhibit similar biological activity. It does not dock, simulate
            or train a model on your query — it retrieves your molecule's nearest
            structural neighbours from a curated slice of ChEMBL and transfers their
            experimentally annotated targets to the query.
          </p>
          <ol className="help-steps">
            <li>Your SMILES is parsed with RDKit and converted to a <b>Morgan fingerprint</b> (radius 2, 2048 bits — i.e. ECFP4).</li>
            <li>It is compared by <b>Tanimoto similarity</b> against every molecule in the database.</li>
            <li>The <b>k = 10 nearest neighbours</b> are kept — these are the "top hits".</li>
            <li>Every target annotated for those 10 hits is collected, and each target is scored by the fraction of the 10 hits that are active against it. That fraction is the <b>reliability score</b>.</li>
          </ol>
        </section>

        <section className="card section sec-targets" id="run-a-query">
          <div className="section-head"><h2>2 · Running a query</h2></div>
          <ol className="help-steps">
            <li>
              Paste a <b>SMILES string</b> into the query box on the home page. One
              molecule per query. Salts, counter-ions and mixtures should be stripped
              first — submit the parent structure only.
            </li>
            <li>
              If you do not have a SMILES to hand, press one of the <b>example
              buttons</b> (Aspirin, Ibuprofen, Imatinib), or copy a SMILES from a
              ChEMBL or PubChem compound page.
            </li>
            <li>
              Press <b>Predict targets</b> (or hit Enter). A prediction normally
              returns in well under a second.
            </li>
          </ol>
          <p>
            Try this to see a full set of results:
          </p>
          <pre className="help-code">{EXAMPLE_SMILES}</pre>
          <p className="subtle">
            Stereochemistry and charge state are accepted but have little effect:
            Morgan fingerprints at radius 2 largely ignore them, so a racemate and a
            single enantiomer return much the same neighbours.
          </p>
        </section>

        <section className="card section sec-hits" id="reading-results">
          <div className="section-head"><h2>3 · Reading the results</h2></div>
          <p>Four panels appear below the query box, in order:</p>
          <dl className="help-dl">
            <dt>Query Molecule</dt>
            <dd>
              The structure as MolTarPred parsed it, next to the SMILES you
              submitted. <b>Check this first.</b> If the drawing is not the molecule
              you meant, the rest of the page is answering the wrong question.
            </dd>

            <dt>N Predicted Targets for this Query Molecule</dt>
            <dd>
              The ranked prediction, highest reliability first. The heading states
              how many targets were predicted. Each row gives the
              target name, the organism, the reliability bar and a link to the target
              in ChEMBL. Click any column header to re-sort — for example by
              organism, to separate human targets from the rest. Results are paged
              ten at a time, and <b>↓ Download CSV</b> exports the whole ranked list,
              not just the visible page.
            </dd>

            <dt>Explore the Most Similar Molecules Supporting a Predicted Target</dt>
            <dd>
              The evidence behind a single prediction — see
              <a href="#transparency" onClick={scrollToSection}> model transparency</a> below. Pick a target
              from the dropdown and you see exactly which of the 10 nearest
              neighbours are annotated against it, with their structures and their
              similarity to your query, above a sentence stating how that target's
              reliability score was arrived at. This is the panel that tells you
              <i> why</i> a target was predicted, and it is the one to use when
              deciding whether to believe a hit.
            </dd>

            <dt>Top 10 Similar Molecules</dt>
            <dd>
              The neighbourhood itself: the 10 nearest ChEMBL ligands with their
              Tanimoto similarity, ChEMBL links and structures, shown next to your
              query for visual comparison. Also exportable as CSV.
            </dd>
          </dl>
        </section>

        <section className="card section sec-similar" id="reliability">
          <div className="section-head"><h2>4 · Interpreting the reliability score</h2></div>
          <p>
            The reliability score is simply <b>(number of the 10 nearest neighbours
            annotated against that target) ÷ 10</b>. A score of 0.70 means 7 of the
            10 hits are known binders of that target. It is a measure of
            <b> consensus among neighbours</b>, not a probability and not an affinity.
          </p>
          <table className="help-table">
            <thead>
              <tr><th>Score</th><th>Reading</th><th>What to do</th></tr>
            </thead>
            <tbody>
              <tr>
                <td><span className="rel-chip high">≥ 0.6</span></td>
                <td>Strong consensus — most neighbours share this target.</td>
                <td>Treat as the leading hypothesis; worth testing.</td>
              </tr>
              <tr>
                <td><span className="rel-chip mid">0.3 – 0.6</span></td>
                <td>Moderate — a substantial minority of neighbours agree.</td>
                <td>Plausible. Check the supporting hits before acting.</td>
              </tr>
              <tr>
                <td><span className="rel-chip low">&lt; 0.3</span></td>
                <td>Weak — one or two neighbours carry this annotation.</td>
                <td>Treat as a lead for off-target screening at most.</td>
              </tr>
            </tbody>
          </table>
          <p>
            <b>Always read the score together with the similarity of the hits that
            support it.</b> A reliability of 0.9 built on neighbours at Tanimoto 0.30
            is much weaker evidence than 0.4 built on neighbours at 0.85. As a rough
            guide, neighbours above <b>Tanimoto 0.7</b> are chemically close enough
            that shared targets are a reasonable expectation; below <b>0.4</b> the
            similarity principle is stretched thin.
          </p>
          <p className="subtle">
            A low score can also simply mean a sparsely annotated target. Targets
            that few ChEMBL ligands have been tested against cannot score highly,
            however real the interaction is.
          </p>
        </section>

        <section className="card section sec-hits" id="transparency">
          <div className="section-head"><h2>5 · Model transparency</h2></div>
          <p>
            MolTarPred is not a black box. There are no learned weights and no
            hidden representation: every prediction is a direct, inspectable
            consequence of a handful of retrieved molecules and their published
            bioactivity annotations. For any target in the list you can see the
            complete evidence behind it.
          </p>
          <p>
            That is what the <b>Explore the Most Similar Molecules Supporting a
            Predicted Target</b> panel is for. Select a target and it shows:
          </p>
          <ul className="help-list">
            <li>
              <b>The derivation of the score, in words.</b> A sentence such as
              "<i>3 of the 10 most similar molecules to the query molecule are also
              active against Tyrosine-protein kinase ABL1 → reliability 30%</i>".
              That is the whole calculation — nothing else contributes to the score.
            </li>
            <li>
              <b>The supporting molecules themselves.</b> The structures of exactly
              those neighbours, each with its Tanimoto similarity to your query and
              a link to its ChEMBL entry, so you can check the underlying assay
              data at source.
            </li>
          </ul>
          <p>
            In practice this means you can audit any prediction rather than take it
            on trust. If a target is supported by three close analogues, you can see
            that. If it rests on a single remote neighbour, you can see that too —
            and the two cases warrant very different follow-up, even where the
            reliability scores are similar.
          </p>
        </section>

        <section className="card section sec-targets" id="good-practice">
          <div className="section-head"><h2>6 · Good practice &amp; limitations</h2></div>
          <ul className="help-list">
            <li>
              <b>Predictions are hypotheses.</b> MolTarPred ranks targets for
              experimental follow-up; it does not confirm binding.
            </li>
            <li>
              <b>Check the organism column.</b> Predicted targets are not all human —
              rat, mouse and bacterial targets are common in ChEMBL and may not be
              what you want.
            </li>
            <li>
              <b>Absence of evidence.</b> A target missing from the list may simply
              never have been assayed against this chemotype. MolTarPred cannot
              predict a target that has no annotated ligands in the database.
            </li>
            <li>
              <b>Querying a known drug returns itself.</b> The served database is
              unmasked, so a ChEMBL compound retrieves itself at similarity 1.00.
              That is correct for a lookup tool, but remember it when judging the
              neighbourhood.
            </li>
          </ul>
        </section>

        <section className="card section sec-hits" id="faq">
          <div className="section-head"><h2>7 · Troubleshooting</h2></div>
          <dl className="help-dl">
            <dt>"Invalid SMILES string."</dt>
            <dd>
              RDKit could not parse the input. Check for unbalanced brackets or ring
              closures, stray whitespace, or a name/InChI pasted where a SMILES was
              expected. Convert names and InChI to SMILES first.
            </dd>
            <dt>No targets were returned</dt>
            <dd>
              The molecule parsed, but none of its ten nearest neighbours carry a
              usable target annotation. This usually means the query sits in a very
              sparse region of the database.
            </dd>
            <dt>The results look unrelated to my molecule</dt>
            <dd>
              Look at the Tanimoto values in the similar-molecules panel. If the best
              is below about 0.4, the neighbourhood is too distant for the similarity
              principle to carry, and the ranking should not be relied on.
            </dd>
            <dt>Can I query several molecules at once?</dt>
            <dd>
              No — MolTarPred takes one molecule per query. Submit each compound
              separately.
            </dd>
          </dl>
        </section>

        <div className="help-cta">
          <a className="btn" href="#/">Start predicting →</a>
        </div>

        <footer>MolTarPred v2 . Powered by ChEMBL</footer>
      </main>
    </>
  );
}

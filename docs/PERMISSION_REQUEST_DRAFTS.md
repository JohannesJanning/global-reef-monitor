# Permission Request Drafts & Historical Git Remediation Plan

> **STATUS: DRAFT — DO NOT SEND WITHOUT OWNER APPROVAL**
>
> **No emails have been sent and no Git history has been rewritten.** This document contains (1) ready-to-review draft permission inquiries for UNEP-WCMC and CoralWatch / University of Queensland, and (2) an owner decision guide for handling historical commits on `main` (`5c73d2d`–`2d49d28`) that previously contained UNEP-WCMC-derived and unlicensed CoralWatch artifacts.

---

## Part 1 — Draft Email to UNEP-WCMC

> **DRAFT — DO NOT SEND WITHOUT OWNER APPROVAL**

- **To:** `business-support@unep-wcmc.org` (UNEP-WCMC Data Licensing & Business Support)
- **Cc:** `[Optional: owner email / cc]`
- **Subject:** Permission Inquiry — Derived Reef Area Summaries from *Global Distribution of Coral Reefs v4.1* (Global Reef Monitor)

```text
Dear UNEP-WCMC Data Licensing Team,

I am writing to inquire about written permission and licensing terms for using derived summary statistics from the UNEP-WCMC Global Distribution of Coral Reefs v4.1 (2021) dataset (https://data.unep-wcmc.org/datasets/1; DOI: 10.34892/t2wk-5t34) in an open scientific visualization project.

Project Overview
----------------
- Project Name: Global Reef Monitor (GRM)
- Live Website: https://reef-monitor.app/
- Source Repository: https://github.com/JohannesJanning/global-reef-monitor
- Purpose: Educational and scientific visualization of historical ocean warming (1854–present), satellite thermal bleaching stress (NOAA Coral Reef Watch), and global coral reef thermal risk.
- Code License: The project's own source code is released under the Apache License 2.0, while third-party datasets are explicitly excluded from the Apache 2.0 grant and documented under their own licenses in THIRD_PARTY_NOTICES.md.

Current Compliance Status
-------------------------
During a recent internal licensing and provenance audit, we identified that the UNEP-WCMC General Data License prohibits redistribution of the dataset (and derivative works) and restricts commercial use without prior written consent. Out of respect for these terms, we have proactively removed all UNEP-WCMC v4.1-derived files (including reefs_points.bin and UNEP-WCMC area summaries) from our active branch and public deployment, and transitioned the live platform to strictly public-domain / CC0 reef reference layers.

Specific Permission Request
---------------------------
If we wish in the future to restore wall-to-wall reef polygon area summaries (for example, aggregated mapped reef area in km² by ocean basin or sovereign territory/EEZ, without redistributing the underlying UNEP-WCMC vector polygons), could you please advise on:

1. Whether UNEP-WCMC can grant written permission to publish aggregated, non-reconstructible reef area summaries (e.g., basin-level and country/EEZ-level km² totals derived from v4.1) on our public website (https://reef-monitor.app/) and in our public GitHub repository, with full citation and attribution to UNEP-WCMC, WorldFish Centre, WRI, and TNC (2021).
2. Whether any separate license or data-sharing agreement would be required if the repository remains publicly forkable on GitHub (with THIRD_PARTY_NOTICES.md explicitly stating that UNEP-WCMC-derived figures are NOT covered by Apache 2.0 and may not be commercially reused or redistributed without UNEP-WCMC's permission).
3. What commercial or institutional licensing pathway would apply should Global Reef Monitor ever expand beyond non-commercial educational and research use.

We will not reintroduce any UNEP-WCMC v4.1-derived figures or datasets unless and until we receive explicit written permission and agreed terms from UNEP-WCMC.

Thank you very much for your time and for maintaining this vital global marine biodiversity resource.

Kind regards,

[Johannes Janning / Project Owner Name]
[Email Address]
[Optional: Affiliation / Website]
[Date]
```

---

## Part 2 — Draft Email to CoralWatch / University of Queensland (& ALA BioCollect)

> **DRAFT — DO NOT SEND WITHOUT OWNER APPROVAL**

- **To:** `info@coralwatch.org` (CoralWatch, The University of Queensland)
- **Cc:** `support@ala.org.au` (Atlas of Living Australia / BioCollect Support)
- **Subject:** Data License Clarification & Authorized Structured API Access Inquiry — CoralWatch Diver Surveys (Global Reef Monitor)

```text
Dear CoralWatch Team (and Atlas of Living Australia Support),

I am writing to respectfully request clarification regarding the redistribution license and authorized programmatic access options for public CoralWatch Coral Health Chart diver survey records.

Project Overview
----------------
- Project Name: Global Reef Monitor (GRM)
- Live Website: https://reef-monitor.app/
- Source Repository: https://github.com/JohannesJanning/global-reef-monitor
- Purpose: Open educational and scientific 3D globe visualizing historical ocean warming, NOAA Coral Reef Watch satellite thermal stress, and coral reef health indicators.
- Code License: Our original source code is licensed under Apache License 2.0, while third-party datasets remain strictly under their own licenses and attribution requirements (documented in THIRD_PARTY_NOTICES.md).

Current Compliance Status
-------------------------
During a recent licensing and data-governance audit, we noticed that our prototype had previously cached public CoralWatch survey observations (coralwatch_surveys.json) without verified open redistribution terms or confirmation of an officially authorized automated API endpoint. Out of respect for CoralWatch, the University of Queensland, and citizen-science contributors, we have proactively removed coralwatch_surveys.json and our automated fetching script from our active branch and public deployment until we receive explicit clarification and permission.

Questions & Permission Request
------------------------------
If you are open to CoralWatch observations being displayed on Global Reef Monitor with full credit and direct links back to CoralWatch, could you please clarify:

1. Data License & Redistribution Terms: Under what specific license (for example, CC BY 4.0, CC BY-NC 4.0, or institutional terms of use) are public, non-personal CoralWatch survey records (latitude/longitude, survey date, reef/site name, Coral Health Chart scores 1–6) made available? Are we permitted to display and/or cache summarized or individual public observations on https://reef-monitor.app/ and in our public repository with attribution to CoralWatch / The University of Queensland (Siebeck et al., 2006)?
2. Authorized Structured API Access: Is there an officially supported structured API (directly from CoralWatch or via the Atlas of Living Australia / ALA BioCollect public APIs) that is authorized for low-frequency automated updates (e.g., once daily via scheduled workflow), and what authentication, rate limits, user-agent identification, or terms of service must be followed?
3. Attribution & Downstream Use Constraints: What exact attribution wording, links, and non-commercial or redistribution caveats should we include in our user interface and THIRD_PARTY_NOTICES.md?

We will keep all CoralWatch data and ingestion scripts disabled unless and until we receive written confirmation of permitted license terms and an authorized access method.

Thank you very much for your guidance and for your inspiring citizen-science work protecting coral reefs worldwide.

Kind regards,

[Johannes Janning / Project Owner Name]
[Email Address]
[Optional: Affiliation / Website]
[Date]
```

---

## Part 3 — Historical Git & Artifact Remediation Plan

> **IMPORTANT:** Do **NOT** rewrite Git history without explicit repository-owner approval. No history-rewriting commands have been executed during this audit.

### 3.1 Summary of Historical Exposure on `main`

Prior commits on `main` from **`5c73d2d`** (*Initial release of Reef Pulse 3D Ocean & Coral Reef Observatory (1854-2026)*) through **`2d49d28`** (*Configure custom domain reef-monitor.app for GitHub Pages*) — 7 commits total (`5c73d2d`, `9dd7da0`, `235aa16`, `f20cb47`, `d313397`, `00fc2d2`, `2d49d28`) — committed restricted third-party artifacts into the repository's Git history, specifically:

- **`data/processed/reefs_points.bin`** — derived from UNEP-WCMC *Global Distribution of Coral Reefs v4.1* (subject to the UNEP-WCMC General Data License prohibiting redistribution without written permission).
- **`data/processed/coralwatch_surveys.json`** — snapshot of CoralWatch diver survey observations lacking confirmed open-redistribution licensing.
- *(Audit note for strict purge)*: If pursuing Option B below, also verify whether closely coupled UNEP-WCMC-indexed binary/CSV derivatives introduced in `5c73d2d` (such as `data/processed/reef_country_idx.bin`, `data/processed/rt_reef_dhw.bin`, and any UNEP-WCMC reef-area columns in `outputs/basin_risk_summary.csv` or `scripts/fetch_coralwatch.py`) should be included in the purge list.

---

### 3.2 Owner Remediation Options

#### Option A — Clean Forward Commit (Recommended Default Unless Strict Historical Removal Is Required)

**Action:** Merge the remediated branch (`remediation/audit-2026-12`) into `main` via a normal merge or fast-forward commit and redeploy GitHub Pages.

- **Effect:**
  - Completely removes `data/processed/reefs_points.bin`, `data/processed/coralwatch_surveys.json`, and related restricted artifacts from `HEAD`, future releases, ZIP downloads of `main`, shallow clones (`git clone --depth 1`), and the live website (`https://reef-monitor.app/`).
  - Replaces them with cleanly licensed open data (GCBD CC0 1.0, Natural Earth Public Domain, NOAA ERSSTv6, NOAA CRW `2003–present`, C3S ERA5 CC BY 4.0, NASA GIBS, etc.).
- **Pros:**
  - Non-destructive; preserves commit SHAs, issue/PR references, and local clone continuity.
  - Zero disruption to contributors or CI/CD workflows.
  - Immediately stops live distribution on GitHub Pages and in current downloads.
- **Limitations:**
  - Historical blobs remain reachable in Git history (`git show 5c73d2d:data/processed/reefs_points.bin`) on GitHub unless purged via Option B.

---

#### Option B — Owner-Approved `git filter-repo` History Purge + Force-Push (Strict Historical Removal)

**When to choose:** Select Option B if the repository owner wants zero copies of `reefs_points.bin` and `coralwatch_surveys.json` remaining in the repository's Git object graph, or if a rightsholder (UNEP-WCMC or CoralWatch) specifically requests historical removal.

**Owner-Executed Procedure (Manual — Run Only After Explicit Owner Decision):**

1. **Create an offline backup mirror** before rewriting anything:
   ```bash
   git clone --mirror https://github.com/JohannesJanning/global-reef-monitor.git global-reef-monitor-backup.git
   ```
2. **Create a separate fresh mirror working copy** for the rewrite and install `git-filter-repo` (`brew install git-filter-repo` or `pip install git-filter-repo`):
   ```bash
   git clone --mirror https://github.com/JohannesJanning/global-reef-monitor.git global-reef-monitor-rewrite.git
   cd global-reef-monitor-rewrite.git
   ```
3. **Confirm exact paths to purge** across `5c73d2d..2d49d28`. At minimum, purge the restricted files below (add any additional confirmed UNEP-WCMC-derived paths if desired):
   ```bash
   git filter-repo --invert-paths \
     --path data/processed/reefs_points.bin \
     --path data/processed/coralwatch_surveys.json
   ```
   *(Optional: if purging all UNEP-WCMC-indexed binaries and the CoralWatch scraper from history as well, also pass `--path data/processed/reef_country_idx.bin --path data/processed/rt_reef_dhw.bin --path scripts/fetch_coralwatch.py` — note that any remaining commits referencing those paths will have those files omitted, so verify the final `HEAD` tip builds and passes tests cleanly.)*
4. **Verify complete removal from all refs:**
   ```bash
   git log --all --stat -- data/processed/reefs_points.bin data/processed/coralwatch_surveys.json
   ```
   The command above should return **empty output**.
5. **Force-push rewritten refs to `origin`** (ensure branch protection rules on `main` are temporarily adjusted if necessary, then restored afterward):
   ```bash
   git push origin --force --all
   git push origin --force --tags
   ```
6. **Clean up hosted GitHub artifacts & request cache purge:**
   - Trigger a fresh GitHub Pages deployment from the rewritten `main` branch.
   - Delete prior GitHub Actions workflow runs / Pages artifacts that bundled the old `_site` snapshot.
   - Contact **GitHub Support** (`https://support.github.com/`) to request immediate server-side garbage collection / cache clearing of dangling commit objects (`5c73d2d`–`2d49d28`), because GitHub otherwise keeps unreachable commits accessible via direct SHA URLs until background GC runs.

**Critical Public Fork, Clone & Archive Caveats:**
- **Broken clones & rewritten SHAs:** Force-pushing changes every commit hash from `5c73d2d` onward. All collaborators and local checkouts must re-clone or hard-reset (`git fetch origin && git reset --hard origin/main`); open PRs based on old SHAs will need rebasing or recreation.
- **Forks and external clones are NOT rewritten:** If anyone has already forked `JohannesJanning/global-reef-monitor` on GitHub or cloned it locally, a force-push on `origin` does **not** alter existing forks or external copies. On GitHub, commit objects shared with forks can also keep old SHAs visible in the fork network unless GitHub Support detaches/clears caches or fork owners delete/re-sync.
- **Third-party archives:** External crawlers or software archives (such as Software Heritage or the Wayback Machine) operate independently of `origin` and require separate takedown/update requests if historical snapshots were captured.

---

### 3.3 Repository Owner Decision Checklist

- [ ] Decide between **Option A** (clean forward merge — recommended default) and **Option B** (`git filter-repo` history purge + force-push + GitHub Support cache clearance).
- [ ] Decide whether to send **Part 1 (UNEP-WCMC draft)** if wall-to-wall v4.1 reef area summaries are desired in the future.
- [ ] Decide whether to send **Part 2 (CoralWatch / ALA draft)** if live diver survey overlays are desired in the future.
- [ ] If any written permission or license clarification is granted, archive the correspondence securely, update `THIRD_PARTY_NOTICES.md` and `web/THIRD_PARTY_NOTICES.md` with the exact agreed wording, and only then re-enable the corresponding data pipeline.

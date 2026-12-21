#!/usr/bin/env python3
"""Zero-dependency offline smoke & hygiene test suite for uap-nuclear-spatial-audit."""
import ast, json, os, re, unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

class TestRepoIntegrity(unittest.TestCase):
    def test_required_files_and_figure(self):
        for rel in ("README.md", "LICENSE", "CITATION.cff", "paper/manuscript.md", "figures/fig4_uap_nuclear_audit.png"):
            fp = os.path.join(REPO, rel)
            self.assertTrue(os.path.exists(fp) and os.path.getsize(fp) > 100, msg=f"Missing {rel}")

    def test_archived_results_valid_json(self):
        for rel in ['results/uap_nuclear_audit.json']:
            with open(os.path.join(REPO, rel)) as f:
                data = json.load(f)
            self.assertTrue(isinstance(data, dict) and len(data) > 0, msg=f"Empty JSON {rel}")

    def test_scripts_syntax_and_portability(self):
        sdir = os.path.join(REPO, "scripts")
        for fn in os.listdir(sdir):
            if fn.endswith(".py"):
                with open(os.path.join(sdir, fn)) as f:
                    src = f.read()
                ast.parse(src, filename=fn)
                self.assertNotIn("/Users/", src, msg=f"Hardcoded path in {fn}")

    def test_only_approved_public_emails(self):
        allowed = {"me@gautamsharda.com"}
        email_re = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
        for root_d, dirs, files in os.walk(REPO):
            dirs[:] = [d for d in dirs if d not in (".git", "__pycache__", "raw_days", "ds003061", "ds003374", "osf_68wy2", "tpp_live")]
            for fn in files:
                if fn.endswith((".py", ".md", ".cff", ".c", ".html")):
                    with open(os.path.join(root_d, fn), errors="ignore") as f:
                        txt = f.read()
                    for em in email_re.findall(txt):
                        self.assertIn(em.lower(), allowed, msg=f"Unexpected email {em} in {fn}")

if __name__ == "__main__":
    unittest.main()

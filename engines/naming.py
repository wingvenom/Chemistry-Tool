"""IUPAC names for the 3D view, looked up on PubChem (needs an internet connection)."""
import json
import threading
import urllib.error
import urllib.parse
import urllib.request

from rdkit import Chem

URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/property/IUPACName/JSON"
NOT_FOUND = "No IUPAC name found on PubChem"
OFFLINE = "Name lookup failed (check your internet)"


def fetch(smiles):
    """Ask PubChem for the name. Returns (text, keep_in_cache)."""
    data = urllib.parse.urlencode({"smiles": smiles}).encode()
    try:
        with urllib.request.urlopen(URL, data=data, timeout=15) as reply:
            found = json.load(reply)["PropertyTable"]["Properties"][0]
        return found.get("IUPACName", NOT_FOUND), True
    except urllib.error.HTTPError as exc:
        if exc.code in (400, 404):  # PubChem does not know this structure
            return NOT_FOUND, True
        return OFFLINE, False
    except Exception:
        return OFFLINE, False


class NameLookup:
    def __init__(self, widget, on_ready):
        self.widget, self.on_ready = widget, on_ready
        self.names, self.pending, self.failed = {}, {}, {}

    def name_for(self, mol, atom_ids):
        """Name of the molecule made of these atoms; returns at once."""
        try:
            part = Chem.RWMol(mol)
            for i in sorted(set(range(mol.GetNumAtoms())) - set(atom_ids), reverse=True):
                part.RemoveAtom(i)
            Chem.SanitizeMol(part)
            smiles = Chem.MolToSmiles(Chem.RemoveHs(part))
        except Exception:
            return ""
        if smiles in self.names:
            return self.names[smiles]
        if smiles in self.failed:  # show the problem once, retry next time
            return self.failed.pop(smiles)
        if smiles not in self.pending:
            result = self.pending[smiles] = []
            threading.Thread(target=lambda: result.append(fetch(smiles)), daemon=True).start()
            self.widget.after(150, self.check, smiles)
        return "Looking up name…"

    def check(self, smiles):
        # runs on the main thread, because Tk must not be touched from the worker
        if not self.pending[smiles]:
            self.widget.after(150, self.check, smiles)
            return
        text, keep = self.pending.pop(smiles)[0]
        (self.names if keep else self.failed)[smiles] = text
        self.on_ready()

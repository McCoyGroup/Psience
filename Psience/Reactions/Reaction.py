
__all__ = [
    "Reaction"
]

import collections
import inspect
import warnings

import numpy as np
import McUtils.Numputils as nput
import McUtils.Devutils as dev
from ..Molecools import Molecule
from ..Thermo import IdealGasThermochemistry

from .ProfileGenerator import ProfileGenerator


class Reaction:
    """
    A reaction between separated reactant and product molecules, together with the reactant and
    product complexes (all reactants, or all products, as one `Molecule` with a common atom order)
    that serve as reaction-profile endpoints.

    Constructing a `Reaction` only stores state: unless given, each complex is the concatenation
    of its molecules (reordered by `atom_mapping` for the reactants), so the reactant and product
    atoms must already correspond. Preparing complexes for species given separately (mapping atoms,
    separating fragments, placing the reactants at the product geometry, optimizing, aligning) is
    done by the follow-up methods `map_atoms`, `expand_fragments`, `place_reactants_from_products`,
    `optimize` and `align`, each of which returns a new `Reaction`, or all at once by
    `from_molecules` / `from_smiles`.
    """

    def __init__(self,
                 reactants: 'list[Molecule]',
                 products: 'list[Molecule]',
                 *,
                 reactant_complex: Molecule = None,
                 product_complex: Molecule = None,
                 atom_mapping=None,
                 energy_evaluator=None,
                 profile_generator=None
                 ):
        """
        :param reactants: the separated reactants
        :type reactants: list[Molecule]
        :param products: the separated products
        :type products: list[Molecule]
        :param reactant_complex: the reactant complex, in the product complex's atom order;
        the (mapped) concatenation of `reactants` if not given
        :type reactant_complex: Molecule | None
        :param product_complex: the product complex; the concatenation of `products` if not given
        :type product_complex: Molecule | None
        :param atom_mapping: for each product-complex atom, the index of the corresponding atom in
        the concatenated reactants
        :type atom_mapping: Iterable[int] | None
        :param energy_evaluator: the default energy evaluator for optimizations and thermochemistry
        :param profile_generator: the default profile generator
        """
        self.reactants = list(reactants)
        self.products = list(products)
        self.atom_mapping = None if atom_mapping is None else np.asanyarray(atom_mapping, dtype=int)
        self._reactant_complex = reactant_complex
        self._product_complex = product_complex
        self.energy_evaluator = energy_evaluator
        self.profile_generator = profile_generator

    def __repr__(self):
        def formula(mols):
            return " + ".join("".join(m.atoms) if len(m.atoms) < 6 else f"<{len(m.atoms)} atoms>" for m in mols)
        return f"{type(self).__name__}({formula(self.reactants)} -> {formula(self.products)})"

    @property
    def reactant_complex(self) -> Molecule:
        """
        The reactant complex, in the product complex's atom order
        """
        if self._reactant_complex is None:
            rc = self.concatenate_molecules(self.reactants)
            if self.atom_mapping is not None:
                rc = rc.permute_atoms(self.atom_mapping)
            self._reactant_complex = rc
        return self._reactant_complex
    @property
    def product_complex(self) -> Molecule:
        """
        The product complex
        """
        if self._product_complex is None:
            self._product_complex = self.concatenate_molecules(self.products)
        return self._product_complex

    def modify(self,
               reactants=dev.default,
               products=dev.default,
               *,
               reactant_complex=dev.default,
               product_complex=dev.default,
               atom_mapping=dev.default,
               energy_evaluator=dev.default,
               profile_generator=dev.default
               ) -> 'Reaction':
        """
        A copy with the given state replaced

        :return: the new reaction
        :rtype: Reaction
        """
        return type(self)(
            self.reactants if dev.is_default(reactants) else reactants,
            self.products if dev.is_default(products) else products,
            reactant_complex=self._reactant_complex if dev.is_default(reactant_complex) else reactant_complex,
            product_complex=self._product_complex if dev.is_default(product_complex) else product_complex,
            atom_mapping=self.atom_mapping if dev.is_default(atom_mapping) else atom_mapping,
            energy_evaluator=self.energy_evaluator if dev.is_default(energy_evaluator) else energy_evaluator,
            profile_generator=self.profile_generator if dev.is_default(profile_generator) else profile_generator
        )

    @classmethod
    def concatenate_molecules(cls, mols) -> Molecule:
        """
        Combine molecules into one, keeping their atom order, bonds, and (if all are known) their total charge.
        A single molecule is returned as is.

        :param mols: the molecules
        :type mols: list[Molecule]
        :return: the combined molecule
        :rtype: Molecule
        """
        mols = list(mols)
        if len(mols) == 0:
            raise ValueError("need at least one molecule")
        if len(mols) == 1:
            return mols[0]
        atoms = sum([tuple(m.atoms) for m in mols], ())
        masses = np.concatenate([m.masses for m in mols])
        coords = np.concatenate([m.coords for m in mols], axis=0)
        mol_shift = np.cumsum([0] + [len(m.atoms) for m in mols])
        bonds = sum(
            [
                [[b[0] + shift, b[1] + shift] + list(b[2:]) for b in (mol.bonds if mol.bonds is not None else [])]
                for mol, shift in zip(mols, mol_shift)
            ],
            []
        )
        charges = [m.charge for m in mols]
        return Molecule(
            atoms,
            coords,
            masses=masses,
            bonds=bonds,
            charge=sum(charges) if all(c is not None for c in charges) else None
        )

    # region Atom mapping

    def get_atom_mapping(self, method=None):
        """
        The reactant-to-product atom mapping: for each product-complex atom, the index of the corresponding
        atom in the concatenated reactants. Methods:

        - `'map_numbers'`: atom-map numbers from atom-mapped SMILES (e.g. `[CH2:1]=[CH2:2]`); unmapped atoms
          must be hydrogens, which follow the mapped atoms they are bonded to
        - `'identity'`: the atoms already correspond (same elements and bonds in the same order)
        - `'substructure'`: each species on the side with more molecules is matched (ignoring bond orders)
          as a disjoint subgraph of the other side, which covers associations, cycloadditions and their reverses
        - `'order'`: the atoms correspond in order (same element sequence), whatever the bonds
        - `None` (default): the stored `atom_mapping`, else the first of `'map_numbers'`, `'identity'`,
          `'substructure'` that applies, else `'order'` with a warning

        Reactions that both break and form bonds within a species need an explicit mapping or mapped SMILES.

        :param method: the method
        :type method: str | None
        :return: the mapping
        :rtype: np.ndarray
        """
        if method is None:
            if self.atom_mapping is not None:
                return self.atom_mapping
            for m in ('map_numbers', 'identity', 'substructure'):
                perm = self._mapping_methods[m](self)
                if perm is not None:
                    return perm
            perm = self._order_mapping()
            if perm is not None:
                warnings.warn(
                    f"{self}: no atom-map numbers and no subgraph match, assuming the atoms correspond in order"
                )
                return perm
            raise ValueError(
                f"couldn't map the atoms of {self}: no atom-map numbers, the structures differ, and neither side's "
                f"molecules are subgraphs of the other's; pass `atom_mapping` or use atom-mapped SMILES"
            )
        if method not in self._mapping_methods:
            raise ValueError(f"unknown mapping method {method!r}; options are {list(self._mapping_methods)}")
        perm = self._mapping_methods[method](self)
        if perm is None:
            raise ValueError(f"atom mapping with method {method!r} failed for {self}")
        return perm

    def _check_compositions(self):
        r_atoms = sum([tuple(m.atoms) for m in self.reactants], ())
        p_atoms = sum([tuple(m.atoms) for m in self.products], ())
        if sorted(r_atoms) != sorted(p_atoms):
            raise ValueError(f"reactants and products of {self} have different atoms")
        return r_atoms, p_atoms

    @staticmethod
    def _bond_set(mols):
        bonds = set()
        shift = 0
        for m in mols:
            for b in (m.bonds if m.bonds is not None else []):
                bonds.add(tuple(sorted((int(b[0]) + shift, int(b[1]) + shift))))
            shift += len(m.atoms)
        return bonds

    def _identity_mapping(self):
        r_atoms, p_atoms = self._check_compositions()
        if r_atoms != p_atoms or self._bond_set(self.reactants) != self._bond_set(self.products):
            return None
        return np.arange(len(r_atoms))

    def _order_mapping(self):
        r_atoms, p_atoms = self._check_compositions()
        if r_atoms != p_atoms:
            return None
        return np.arange(len(r_atoms))

    @staticmethod
    def _map_numbers(mols):
        nums = []
        for m in mols:
            rdmol = m.rdmol
            if rdmol is None:
                return None
            nums.extend(a.GetAtomMapNum() for a in rdmol.rdmol.GetAtoms())
        return nums

    def _map_number_mapping(self):
        r_atoms, p_atoms = self._check_compositions()
        try:
            r_nums = self._map_numbers(self.reactants)
            p_nums = self._map_numbers(self.products)
        except Exception: # e.g. no RDKit molecule can be built
            return None
        if r_nums is None or p_nums is None or not any(r_nums):
            return None
        r_mapped = {n: i for i, n in enumerate(r_nums) if n != 0}
        p_mapped = {n: i for i, n in enumerate(p_nums) if n != 0}
        if (
                len(r_mapped) != sum(n != 0 for n in r_nums)
                or set(r_mapped) != set(p_mapped)
        ):
            raise ValueError(f"atom-map numbers of {self} are repeated or differ between reactants and products")
        perm = np.full(len(p_atoms), -1)
        for n, j in p_mapped.items():
            if r_atoms[r_mapped[n]] != p_atoms[j]:
                raise ValueError(f"atom-map number {n} labels different elements in reactants and products")
            perm[j] = r_mapped[n]
        # unmapped atoms are hydrogens following the mapped atom they're bonded to
        r_bonds = self._bond_set(self.reactants)
        p_bonds = self._bond_set(self.products)
        def neighbors(bonds, i):
            return [b[1] if b[0] == i else b[0] for b in bonds if i in b]
        used = set(perm[perm >= 0].tolist())
        for j in np.where(perm < 0)[0]:
            if p_atoms[j] != 'H':
                raise ValueError(f"heavy atom {j} ({p_atoms[j]}) of the products has no atom-map number")
            parents = [k for k in neighbors(p_bonds, j) if perm[k] >= 0]
            if len(parents) != 1:
                raise ValueError(f"unmapped hydrogen {j} of the products is not bonded to exactly one mapped atom")
            candidates = [
                i for i in neighbors(r_bonds, perm[parents[0]])
                if r_atoms[i] == 'H' and r_nums[i] == 0 and i not in used
            ]
            if len(candidates) == 0:
                raise ValueError(
                    f"hydrogen counts on mapped atom {p_nums[parents[0]]} differ between reactants and products; "
                    f"map the migrating hydrogens explicitly"
                )
            perm[j] = candidates[0]
            used.add(candidates[0])
        return perm

    @staticmethod
    def _combined_rdmol(mols):
        rdmols = [m.rdmol for m in mols]
        Chem = rdmols[0].chem_api()
        combined = rdmols[0].rdmol
        for r in rdmols[1:]:
            combined = Chem.CombineMols(combined, r.rdmol)
        return Chem, combined

    def _substructure_mapping(self, max_matches=1000):
        r_atoms, p_atoms = self._check_compositions()
        # match the molecules of the side with more of them into the other side
        forward = len(self.reactants) >= len(self.products)
        fragments, target = (self.reactants, self.products) if forward else (self.products, self.reactants)
        try:
            Chem, target_mol = self._combined_rdmol(target)
            from rdkit.Chem import rdqueries
            params = Chem.AdjustQueryParameters.NoAdjustments()
            params.makeBondsGeneric = True
            queries = []
            for m in fragments:
                # match elements and connectivity only (no bond orders, aromaticity, charges or H counts)
                q = Chem.RWMol(Chem.AdjustQueryProperties(m.rdmol.rdmol, params))
                for a in list(q.GetAtoms()):
                    q.ReplaceAtom(a.GetIdx(), rdqueries.AtomNumEqualsQueryAtom(a.GetAtomicNum()))
                queries.append(q)
            matches = [
                target_mol.GetSubstructMatches(q, uniquify=False, useChirality=False, maxMatches=max_matches)
                for q in queries
            ]
        except Exception: # e.g. no RDKit molecule can be built
            return None
        # find disjoint matches for all fragments, largest first
        order = np.argsort([-len(m.atoms) for m in fragments], kind='stable')
        shifts = np.cumsum([0] + [len(m.atoms) for m in fragments])
        assignment = {}
        def search(k, used):
            if k == len(order):
                return True
            f = order[k]
            for match in matches[f]:
                if used.isdisjoint(match):
                    assignment[f] = match
                    if search(k + 1, used | set(match)):
                        return True
            return False
        if not search(0, frozenset()):
            return None
        # fragment atom index -> target atom index
        frag_to_target = np.empty(shifts[-1], dtype=int)
        for f, match in assignment.items():
            frag_to_target[shifts[f]:shifts[f+1]] = match
        if forward: # fragments are the reactants: product atom j <- reactant atom i
            perm = np.empty(len(p_atoms), dtype=int)
            perm[frag_to_target] = np.arange(len(frag_to_target))
        else: # fragments are the products
            perm = frag_to_target
        return perm

    _mapping_methods = {
        'map_numbers': _map_number_mapping,
        'identity': _identity_mapping,
        'substructure': _substructure_mapping,
        'order': _order_mapping
    }

    def map_atoms(self, atom_mapping=None, method=None) -> 'Reaction':
        """
        A copy whose reactant complex is the concatenated reactants reordered to the product atom order
        (see `get_atom_mapping`)

        :param atom_mapping: an explicit mapping
        :type atom_mapping: Iterable[int] | None
        :param method: the mapping method if no mapping is given
        :type method: str | None
        :return: the mapped reaction
        :rtype: Reaction
        """
        if atom_mapping is None:
            atom_mapping = self.get_atom_mapping(method=method)
        atom_mapping = np.asanyarray(atom_mapping, dtype=int)
        n = sum(len(m.atoms) for m in self.reactants)
        if sorted(atom_mapping.tolist()) != list(range(n)):
            raise ValueError(f"atom mapping must be a permutation of {n} atoms")
        r_atoms = sum([tuple(m.atoms) for m in self.reactants], ())
        if [r_atoms[i] for i in atom_mapping] != list(self.product_complex.atoms):
            raise ValueError("atom mapping pairs atoms of different elements")
        return self.modify(atom_mapping=atom_mapping, reactant_complex=None)

    # endregion

    # region Complex preparation

    def expand_fragments(self, method=dev.default, which='reactants', **expansion_options) -> 'Reaction':
        """
        A copy with the fragments of one complex pushed apart, using one of `get_expansion_methods`

        :param method: the expansion method (the dispatch default if not given)
        :param which: `'reactants'` or `'products'`
        :type which: str
        :param expansion_options: options for the expansion method
        :type expansion_options: dict
        :return: the new reaction
        :rtype: Reaction
        """
        cplx = self._get_complex(which)
        coords = self._expand_coords(cplx.fragment_indices, cplx.coords, method, expansion_options)
        return self._set_complex(which, cplx.modify(coords=coords))

    def place_reactants_from_products(self, fragment_expansion_method=dev.default, **expansion_options) -> 'Reaction':
        """
        A copy whose reactant complex takes the product complex's geometry with its (reactant) fragments
        pushed apart, a starting point for bimolecular profiles. Needs a mapped reaction (`map_atoms`).

        :param fragment_expansion_method: the expansion method, or `None` to keep the product geometry
        :param expansion_options: options for the expansion method
        :type expansion_options: dict
        :return: the new reaction
        :rtype: Reaction
        """
        rc = self.reactant_complex
        pc = self.product_complex
        if tuple(rc.atoms) != tuple(pc.atoms):
            raise ValueError("the reactant and product complexes have different atom orders; call `map_atoms` first")
        coords = pc.coords
        if fragment_expansion_method is not None:
            coords = self._expand_coords(rc.fragment_indices, coords, fragment_expansion_method, expansion_options)
        return self.modify(reactant_complex=rc.modify(coords=coords))

    def optimize(self, evaluator=None, which=('reactants', 'products'), **optimization_options) -> 'Reaction':
        """
        A copy with the complexes optimized

        :param evaluator: the energy evaluator; defaults to `energy_evaluator`, then each complex's own
        :param which: the complexes to optimize
        :type which: str | Iterable[str]
        :param optimization_options: options for `Molecule.optimize`
        :type optimization_options: dict
        :return: the new reaction
        :rtype: Reaction
        """
        if evaluator is None:
            evaluator = self.energy_evaluator
        if isinstance(which, str):
            which = [which]
        new = self
        for w in which:
            new = new._set_complex(w, new._get_complex(w).optimize(evaluator=evaluator, **optimization_options))
        return new

    def align(self) -> 'Reaction':
        """
        A copy with the reactant complex rotated and translated onto the product complex (atoms are not permuted)

        :return: the new reaction
        :rtype: Reaction
        """
        rc = self.reactant_complex
        pc = self.product_complex
        if tuple(rc.atoms) != tuple(pc.atoms):
            raise ValueError("the reactant and product complexes have different atom orders; call `map_atoms` first")
        return self.modify(reactant_complex=pc.align_molecule(rc, permute_atoms=False, align_structures=True))

    def _get_complex(self, which):
        if which == 'reactants':
            return self.reactant_complex
        elif which == 'products':
            return self.product_complex
        else:
            raise ValueError(f"expected 'reactants' or 'products', got {which!r}")
    def _set_complex(self, which, cplx):
        self._get_complex(which) # validate
        # make sure the other complex's default is materialized under the current mapping
        if which == 'reactants':
            return self.modify(reactant_complex=cplx, product_complex=self.product_complex)
        else:
            return self.modify(reactant_complex=self.reactant_complex, product_complex=cplx)

    def _expand_coords(self, fragment_indices, coords, method, options):
        if len(fragment_indices) < 2:
            return coords
        method, opts = self.get_expansion_dispatch().resolve(method)
        return method(fragment_indices, coords, **dict(opts, **options))

    # endregion

    @classmethod
    def from_molecules(cls,
                       reactants,
                       products,
                       *,
                       atom_mapping=None,
                       mapping_method=None,
                       use_product_structure=True,
                       fragment_expansion_method=dev.default,
                       optimize=False,
                       align=True,
                       energy_evaluator=None,
                       profile_generator=None,
                       **expansion_options
                       ) -> 'Reaction':
        """
        A reaction with prepared complexes for separately given species: atoms are mapped (`map_atoms`), the
        product fragments are pushed apart, the reactant complex is placed at the product geometry with its
        fragments pushed apart (`use_product_structure`) or built from the reactants' own geometries with its
        fragments pushed apart, and the complexes are optionally optimized and then aligned.

        :param reactants: the separated reactants
        :type reactants: list[Molecule]
        :param products: the separated products
        :type products: list[Molecule]
        :param atom_mapping: an explicit atom mapping (see `get_atom_mapping`)
        :param mapping_method: the mapping method if no mapping is given
        :param use_product_structure: start the reactant complex from the product geometry
        :type use_product_structure: bool
        :param fragment_expansion_method: how to push fragments apart (`None` to leave them)
        :param optimize: optimize both complexes with `energy_evaluator`
        :type optimize: bool
        :param align: align the reactant complex onto the product complex
        :type align: bool
        :param energy_evaluator: the default energy evaluator
        :param profile_generator: the default profile generator
        :param expansion_options: options for the fragment expansion method
        :type expansion_options: dict
        :return: the reaction
        :rtype: Reaction
        """
        rxn = cls(reactants, products, energy_evaluator=energy_evaluator, profile_generator=profile_generator)
        rxn = rxn.map_atoms(atom_mapping=atom_mapping, method=mapping_method)
        if fragment_expansion_method is not None:
            rxn = rxn.expand_fragments(fragment_expansion_method, which='products', **expansion_options)
        if use_product_structure:
            rxn = rxn.place_reactants_from_products(fragment_expansion_method, **expansion_options)
        elif fragment_expansion_method is not None:
            rxn = rxn.expand_fragments(fragment_expansion_method, which='reactants', **expansion_options)
        if optimize:
            rxn = rxn.optimize()
        if align:
            rxn = rxn.align()
        return rxn

    @classmethod
    def from_smiles(cls, smiles, add_implicit_hydrogens=True, **opts) -> 'Reaction':
        """
        A reaction from reaction SMILES (`reactants>>products`, species separated by `.`), prepared with
        `from_molecules`. Atom-map numbers, if present, define the atom mapping.

        :param smiles: the reaction SMILES
        :type smiles: str
        :param add_implicit_hydrogens: add explicit hydrogens to each species
        :type add_implicit_hydrogens: bool
        :param opts: options for `from_molecules`
        :type opts: dict
        :return: the reaction
        :rtype: Reaction
        """
        if smiles.count(">>") != 1:
            raise ValueError(f"expected reaction SMILES of the form 'reactants>>products', got {smiles!r}")
        reactants, products = [s.strip() for s in smiles.split(">>")]
        reactants = [
            Molecule.from_string(s.strip(), "smi", add_implicit_hydrogens=add_implicit_hydrogens)
            for s in reactants.split(".")
        ]
        products = [
            Molecule.from_string(s.strip(), "smi", add_implicit_hydrogens=add_implicit_hydrogens)
            for s in products.split(".")
        ]
        return cls.from_molecules(reactants, products, **opts)

    @classmethod
    def from_broken_bonds(cls, product_structure, broken_bonds, **opts):
        raise NotImplementedError("building reactions from broken bonds isn't implemented yet")

    def get_modified_bonds(self):
        """
        The bonds that differ between the reactant and product complexes, via `EdgeGraph.graph_difference`

        :return: the two sets of differing bonds
        :rtype: tuple
        """
        return self.reactant_complex.edge_graph.graph_difference(
            self.product_complex.edge_graph
        )

    ReactionCore = collections.namedtuple("ReactionCore", ["indices", "formed", "broken"])
    def get_reaction_core(self):
        """
        The atoms involved in bonds that change, and the bonds themselves

        :return: the reaction core
        :rtype: ReactionCore
        """
        new, old = self.get_modified_bonds()
        return self.ReactionCore(np.unique(np.concatenate([new, old], axis=0)), new, old)

    @classmethod
    def expand_fragments_centroid(cls, inds, coords,
                                  min_distance=1,
                                  add_radius=True,
                                  expansion_factor=.1,
                                  max_iterations=5):
        coords = coords.copy()
        centroids = np.array([
            np.average(coords[i, :], axis=0)
            for i in inds
        ])
        rows, cols = np.triu_indices(len(centroids), k=1)
        initial_centroid_distances = np.linalg.norm(centroids[rows,] - centroids[cols,], axis=1)
        initial_centroids = centroids.copy()

        radii = np.zeros(len(centroids))
        if add_radius:
            for i,x in enumerate(inds):
                if len(x) < 2: continue
                rx, cx = np.triu_indices(len(x), k=1)
                rx = [x[j] for j in rx]
                cx = [x[j] for j in cx]
                radii[i] = np.max(np.linalg.norm(coords[rx, :] - coords[cx, :], axis=1))
        # one minimum distance per fragment pair (the list used to be per fragment but was
        # indexed per pair), padded by the size of the pair's first fragment as before
        min_distance = [min_distance + radii[i] for i in rows]

        for it_no in range(max_iterations):
            for k,(i,j) in enumerate(zip(rows, cols)):
                v = centroids[i] - centroids[j]
                v_norm = np.linalg.norm(v)
                if v_norm < 1e-4:
                    v = np.array([min_distance[k]/(1 + expansion_factor/2), 0, 0])
                di = v * (1 + expansion_factor/2)
                dj = -v * (1 + expansion_factor/2)
                centroids[i] += di
                centroids[j] += dj

            centroid_distances = np.linalg.norm(centroids[rows,] - centroids[cols,], axis=1)
            if all(
                    cd > md and cd >= (1+expansion_factor) * id
                    for md,cd,id in zip(min_distance, centroid_distances, initial_centroid_distances)
            ):
                break

        displacements = centroids - initial_centroids
        for idx, d in zip(inds, displacements):
            coords[idx,] += d[np.newaxis]

        return coords

    @classmethod
    def _separate_coincident_fragments(cls, inds, coords, min_distance, tol=1e-3):
        # fragments with coinciding atoms (e.g. separately built species all at the origin) have no
        # direction to be pushed apart along, so they're first offset along their centroid
        # difference (or x)
        coords = coords.copy()
        for a, b in zip(*np.triu_indices(len(inds), k=1)):
            i, j = inds[a], inds[b]
            dist = np.linalg.norm(coords[i, np.newaxis, :] - coords[np.newaxis, j, :], axis=2)
            if np.min(dist) < tol:
                v = np.average(coords[i,], axis=0) - np.average(coords[j,], axis=0)
                if np.linalg.norm(v) < tol:
                    v = np.array([1., 0., 0.])
                coords[i,] += (min_distance * v / np.linalg.norm(v))[np.newaxis]
        return coords

    @classmethod
    def expand_fragments_nearest(cls, inds, coords, min_distance=5, max_iterations=15):
        coords = cls._separate_coincident_fragments(inds, coords, min_distance)
        rows, cols = np.triu_indices(len(inds), k=1)
        rows = [inds[i] for i in rows]
        cols = [inds[j] for j in cols]

        for it_no in range(max_iterations):
            for (i, j) in zip(rows, cols):
                vecs = coords[i, np.newaxis, :] - coords[np.newaxis, j, :]
                dist = np.linalg.norm(vecs, axis=2)
                x,y = np.unravel_index(np.argmin(dist), (len(i), len(j)))
                md = dist[x, y]
                if md < min_distance:
                    v = vecs[x, y]
                    disp = v * (min_distance / md / 2)
                    coords[i,] += disp[np.newaxis]
                    coords[j,] -= disp[np.newaxis]

            nearest_distances = np.array([
                np.min(
                    np.linalg.norm(coords[i, np.newaxis, :] - coords[np.newaxis, j, :], axis=2)
                )
                for i,j in zip(rows, cols)
            ])

            if np.all(nearest_distances > min_distance):
                break

        return coords

    @classmethod
    def expand_fragments_attractive(cls,
                                    inds, coords,
                                    min_distance=5,
                                    max_displacement=.2,
                                    max_iterations=10,
                                    tol=1e-3
                                    ):
        coords = cls._separate_coincident_fragments(inds, coords, min_distance)
        rows, cols = np.triu_indices(len(inds), k=1)
        rows = [inds[i] for i in rows]
        cols = [inds[j] for j in cols]

        for it_no in range(max_iterations):
            disp_norm = 0
            for (i, j) in zip(rows, cols):
                vecs = coords[i, np.newaxis, :] - coords[np.newaxis, j, :]
                dist = np.linalg.norm(vecs, axis=2)
                vecs = nput.vec_normalize(vecs, norms=dist)
                lj_param = min_distance/dist
                # Lennard-Jones-like forces with their minimum near `min_distance`, pushing close pairs apart
                # and pulling distant ones together (these used to be the gradient, which collapsed close fragments)
                lj_forces = (lj_param**13 - lj_param**7)[:, :, np.newaxis] * vecs
                disps = np.sign(lj_forces) * np.clip(np.abs(lj_forces), 0, max_displacement)

                d = np.sum(np.sum(disps, axis=0), axis=0)

                coords[i,] += d[np.newaxis]
                coords[j,] -= d[np.newaxis]

                disp_norm += np.max(np.abs(disps))

            if disp_norm < tol:
                break

        return coords

    @classmethod
    def get_expansion_methods(cls):
        return {
            'nearest': cls.expand_fragments_nearest,
            'attractive': cls.expand_fragments_attractive,
            'centroid': cls.expand_fragments_centroid
        }

    _expansion_dispatch = dev.uninitialized
    @classmethod
    def get_expansion_dispatch(cls):
        cls._expansion_dispatch = dev.handle_uninitialized(
            cls._expansion_dispatch,
            dev.OptionsMethodDispatch,
            args=(cls.get_expansion_methods,),
            # 'nearest' enforces a minimum interfragment distance; 'attractive' and 'centroid' can leave
            # atoms of different fragments overlapping
            kwargs=dict(default_method='nearest')
        )
        return cls._expansion_dispatch

    def get_profile_generator(self, profile_generator=None, internals=None, **profile_opts) -> ProfileGenerator:
        """
        A profile generator between the reactant and product complexes, via `ProfileGenerator.resolve`.
        The reaction's `energy_evaluator` is passed on, unless given, to generators that require one
        (e.g. `'neb'`, `'reaction-path'`). Generators where it is optional keep their own defaults:
        a composite pipeline's registered evaluators, or the molecules' own evaluators.

        :param profile_generator: the generator (or its name); defaults to the reaction's `profile_generator`
        :param internals: internal coordinates for the generator
        :param profile_opts: options for the generator
        :type profile_opts: dict
        :return: the profile generator
        :rtype: ProfileGenerator
        """
        if profile_generator is None:
            profile_generator = self.profile_generator
        if 'energy_evaluator' not in profile_opts and self.energy_evaluator is not None:
            gen_cls, gen_opts = ProfileGenerator.profile_generator_dispatch().resolve(profile_generator)
            param = None if gen_cls is None else inspect.signature(gen_cls).parameters.get('energy_evaluator')
            if (
                    param is not None
                    and param.default is inspect.Parameter.empty
                    and 'energy_evaluator' not in gen_opts
            ):
                profile_opts['energy_evaluator'] = self.energy_evaluator
        return ProfileGenerator.resolve(
            self.reactant_complex,
            self.product_complex,
            profile_generator=profile_generator,
            internals=internals,
            **profile_opts
        )

    def _get_species_thermochemistry(self, mol, label, evaluator=None, optimize=False, transition_state=False,
                                     **thermo_opts):
        if evaluator is None:
            evaluator = self.energy_evaluator
        if optimize:
            mol = mol.optimize(evaluator=evaluator)
        thermo_opts.setdefault('label', label)
        return IdealGasThermochemistry.from_molecule(
            mol,
            evaluator=evaluator,
            transition_state=transition_state,
            **thermo_opts
        )

    def get_reactant_thermochemistry(self, evaluator=None, optimize=False, **thermo_opts) -> 'list[IdealGasThermochemistry]':
        """
        Ideal-gas thermochemistry of each separated reactant (not the reactant complex), via
        `IdealGasThermochemistry.from_molecule`. The structures must be minima of `evaluator`; pass
        `optimize=True` to optimize each one first (structures built from SMILES are not).

        :param evaluator: the energy evaluator; defaults to the reaction's `energy_evaluator`, then each molecule's own
        :param optimize: whether to optimize each reactant with `evaluator` first
        :type optimize: bool
        :param thermo_opts: options for `IdealGasThermochemistry.from_molecule` (e.g. `quasi_rrho`, `point_group_tolerances`)
        :type thermo_opts: dict
        :return: one thermochemistry object per reactant
        :rtype: list[IdealGasThermochemistry]
        """
        return [
            self._get_species_thermochemistry(mol, f"reactant {i}", evaluator=evaluator, optimize=optimize, **thermo_opts)
            for i, mol in enumerate(self.reactants)
        ]

    def get_product_thermochemistry(self, evaluator=None, optimize=False, **thermo_opts) -> 'list[IdealGasThermochemistry]':
        """
        Ideal-gas thermochemistry of each separated product; see `get_reactant_thermochemistry`

        :param evaluator: the energy evaluator; defaults to the reaction's `energy_evaluator`, then each molecule's own
        :param optimize: whether to optimize each product with `evaluator` first
        :type optimize: bool
        :param thermo_opts: options for `IdealGasThermochemistry.from_molecule`
        :type thermo_opts: dict
        :return: one thermochemistry object per product
        :rtype: list[IdealGasThermochemistry]
        """
        return [
            self._get_species_thermochemistry(mol, f"product {i}", evaluator=evaluator, optimize=optimize, **thermo_opts)
            for i, mol in enumerate(self.products)
        ]

    def get_transition_state_thermochemistry(self, transition_state:Molecule, evaluator=None,
                                             **thermo_opts) -> IdealGasThermochemistry:
        """
        Ideal-gas thermochemistry of a transition state of this reaction (e.g. the TS image of a
        profile), with its imaginary mode excluded. Pair it with `get_reactant_thermochemistry` in
        `Psience.Thermo.tst_ln_rate` for the TST rate.

        :param transition_state: the transition-state structure (a first-order saddle point of `evaluator`)
        :type transition_state: Molecule
        :param evaluator: the energy evaluator; defaults to the reaction's `energy_evaluator`, then the molecule's own
        :param thermo_opts: options for `IdealGasThermochemistry.from_molecule` (e.g. `hessian`, `energy`)
        :type thermo_opts: dict
        :return: the transition state's thermochemistry
        :rtype: IdealGasThermochemistry
        """
        return self._get_species_thermochemistry(transition_state, "transition state", evaluator=evaluator,
                                                 transition_state=True, **thermo_opts)

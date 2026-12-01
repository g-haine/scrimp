# SCRIMP - Simulation and ContRol of Interactions in Multi-Physics
#
# Copyright (C) 2015-2026 ISAE-SUPAERO -- GNU GPLv3
# 
# See the LICENSE file for license information.
#
# github: https://github.com/g-haine/scrimp

"""
- file:             brick.py
- authors:          Giuseppe Ferraro, Ghislain Haine
- date:             31 may 2023
- brief:            class for brick object
"""


class Brick:
    """This class defines a Brick."""

    def __init__(
        self,
        name: str,
        form: str,
        regions: list,
        linear: bool = True,
        dt: bool = False,
        position: str = "constitutive",
        explicit: bool = False,
        mesh_id: int = 0,
        dt_variables=None,
    ):
        """_summary_

        Args:
            name (str): the name of the brick, will be used mainly for plotting purpose.
            form (str): the form in GWFL getfem language.
            regions (list): the regions of mesh where the form applies.
            linear (bool, optional): parameter to help easy identification of linear bricks. Defaults to True.
            dt (bool, optional): parameter to help easy identification of matrices applied to time-derivative of a variable (e.g. mass matrices). Defaults to False.
            position (str, optional): parameter to help easy identification of "where" is the form: in the Dirac structure ('flow' side or 'effort' side), or in the 'constitutive' relations. This serves for both the time-resolution and plotting purposes. Defaults to "constitutive".
            explicit (bool, optional): for nonlinear, non-time-derivative,
                non-source weak-form bricks only. When True, SCRIMP assembles
                the entire contribution once at the last accepted PETSc TS
                time/state (t_n, z_n), stores a distributed RHS vector, and
                holds it fixed through all Newton/line-search trials for the
                next step. The term is not in the implicit Jacobian. This is
                a first-order-in-time lag for that term, even if the implicit
                integrator is BDF2; it does not guarantee exact discrete
                Hamiltonian balance. Defaults to False.
            mesh_id (int, optional): the id of the mesh where the form applies. Defaults to 0.
            dt_variables (tuple[str], optional): for a nonlinear dt=True brick,
                only these unknowns carry a time derivative. For example,
                form="h*p.Test_p", dt_variables=("p",) means h*dt(p),
                not dt(h*p). Omission preserves legacy primitive semantics.
        """

        self._name = name
        self._id_bricks = []
        self._form = form
        self._mesh_id = mesh_id
        self._regions = regions
        # Keep the public region declaration independent of the
        # resolved one-sided region passed to GetFEM.
        self._assembly_regions = None
        self._linear = linear
        self._dt = dt
        self._position = position
        self._explicit = explicit
        if dt_variables is not None:
            if not dt or linear or explicit or position != "flow":
                raise ValueError(
                    "dt_variables requires a nonlinear implicit dt=True flow brick"
                )
            if isinstance(dt_variables, str):
                raise TypeError("dt_variables must be a nonempty tuple/list of state names")
            if not isinstance(dt_variables, (tuple, list)) or not dt_variables:
                raise ValueError("dt_variables must be a nonempty tuple/list")
            if (any(not isinstance(v, str) or not v.isidentifier()
                    for v in dt_variables)
                    or len(set(dt_variables)) != len(dt_variables)):
                raise ValueError("Invalid or duplicate dt_variables")
            dt_variables = tuple(dt_variables)
        self._dt_variables = dt_variables

    def add_id_brick_to_list(self, id_brick: int):
        """This function adds a brick ID to the brick ID list.

        Args:
            id_brick (int): the id of the brick
        """

        self._id_bricks.append(id_brick)

    def get_name(self) -> str:
        """This function returns the name of the brick.

        Returns:
            str: the name of the brick, will be used mainly for plotting purpose
        """

        return self._name

    def get_id_bricks(self) -> list:
        """This function returns the list of integers related to the ids of the bricks.

        Returns:
            list: the list of integers related to the ids of the bricks.
        """

        return self._id_bricks.copy()

    def get_form(self) -> str:
        """This function returns the form of the brick.

        Returns:
            str: the form in GWFL getfem language.
        """

        return self._form

    def get_mesh_id(self) -> int:
        """This function returns the ID of the brick.

        Returns:
            int: the id of the mesh where the form applies.
        """

        return self._mesh_id

    def get_regions(self) -> list:
        """This function returns the regions of the brick.

        Returns:
            list: the regions of mesh where the form applies.
        """

        return self._regions

    def set_assembly_regions(self, regions):
        """Bind the verified one-sided GetFEM region(s), once only."""
        if self._assembly_regions is not None:
            raise ValueError("Brick assembly regions are already bound")
        self._assembly_regions = tuple(int(r) for r in regions)

    def get_assembly_regions(self):
        """Actual GetFEM regions, or original user-declared regions."""
        return (self._regions if self._assembly_regions is None
                else list(self._assembly_regions))

    def get_linear(self) -> bool:
        """This function returns the boolean that defines wether the brick is linear or not.

        Returns:
            bool: parameter to help easy identification of linear bricks.
        """

        return self._linear

    def get_dt_variables(self):
        """Selected time-differentiated unknowns, or None for legacy dt."""
        return self._dt_variables

    def get_dt(self) -> bool:
        """This function returns the boolean that defines wether the matrices applied to time-derivative of a variable or not.

        Returns:
            bool: parameter to help easy identification of matrices applied to time-derivative of a variable (e.g. mass matrices).
        """

        return self._dt

    def get_position(self) -> int:
        """This function returns the id of the position where the form of the brick applies.

        Returns:
            int: the id of the mesh where the form applies. Defaults to 0.
        """

        return self._position

    def get_explicit(self) -> bool:
        """Whether the brick is frozen on the last accepted TS step.

        A nonlinear explicit term is evaluated at (t_n, z_n) once by
        PETSc TS PreStep, not at the Newton trial state for t_{n+1}.

        Returns:
            bool: True for a fully lagged explicit nonlinear weak brick.
        """

        return self._explicit

    def disable_id_bricks(self, gf_model):
        """This function disable the brick in the getfem model."""
        gf_model.disable_bricks(self._id_bricks)

    def enable_id_bricks(self, gf_model):
        """This function enable the brick in the getfem model."""
        gf_model.enable_bricks(self._id_bricks)


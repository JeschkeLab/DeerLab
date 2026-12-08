# model.py - DeerLab's modeling interface
#
# A model is a separable function of its parameters:
#
#     y = A(c, θN) @ θL
#
# with constants c (e.g. the time or distance axis), non-linear parameters θN and linear
# parameters θL. A(c, θN) is the design matrix, one column per linear parameter. Without
# linear parameters, the response is y = A(c, θN).
#
# A model holds a table of its parameters and a fixed core that evaluates A. The model
# operations (addnonlinear, link, relate) do not change the core: they change how the
# model's parameters map to the core's parameters,
#
#     θN_core = expand(θN)    (selection and repetition of elements, relations)
#     θL_core = θL[groups]    (linked linear parameters: their design-matrix columns add up)
#
# and keep a record of the original parameters (Parameter.linked, Model.relations).

import numpy as np
from scipy.optimize import fminbound
from deerlab.classes import UQResult
from deerlab.bootstrap_analysis import bootstrap_analysis
from deerlab.utils import formatted_table, parse_multidatasets
import inspect
from copy import copy,deepcopy
import difflib
import warnings
#===================================================================================
def _warn_deprecated(old, new):
    "Warn that an internal attribute or method is deprecated"
    warnings.warn(f"{old} is deprecated and will be removed in a future release. Use {new} instead.",
                  DeprecationWarning, stacklevel=3)
#===================================================================================

#===================================================================================
class _Elementwise:
    """
    (Private class)

    Parameter attribute with one value per element of the parameter. For a vector parameter
    it is stored as an array, and a scalar assigned to it applies to all elements.
    """
    def __set_name__(self, owner, name):
        self.name, self.storage = name, '_'+name

    def __get__(self, param, owner=None):
        if param is None:
            return self
        return getattr(param, self.storage)

    def __set__(self, param, value):
        if param.size>1:
            if np.ndim(value)==0:
                value = np.full(param.size,value)
            else:
                value = np.asarray(value)
                if value.shape!=(param.size,):
                    raise ValueError(f"The '{self.name}' attribute of the parameter '{param.name}' must be a scalar or have {param.size} elements.")
        setattr(param, self.storage, value)
#===================================================================================

#===================================================================================
class Parameter():
    r"""
    Represents a model parameter or a single parameter vector.

    Attributes
    ----------
    name : string
        Name of the parameter

    size : int
        Number of elements of the parameter. Only linear parameters can have more than one element.

    description : string
        Description of the parameter

    unit : string
        Physical unit of the parameter

    par0 : float or array_like
        Value at which to initialize the parameter at the start of a fit routine.
        Must be specified in the model or latest upon fitting.

    lb : float or array_like
        Lower bound of the parameter. If not specified it is assumed to unbounded.

    ub : float or array_like
        Upper bound of the parameter. If not specified it is assumed to unbounded.

    linear : boolean
        Describes whether the model behaves linearly with respect to the parameter.

    frozen : boolean
        Describes whether the parameter will be frozen at a specific value during a fit.

    value : float
        Value at which the parameter will be frozen during a fit.

    normalization : callable or None
        Normalization function of a linear parameter (see ``Model.addlinear``).

    linked : tuple of strings
        Names of the original parameters that were linked into this parameter (see ``link``).
        Empty if the parameter was not linked.

    For a parameter with several elements, ``par0``, ``lb``, ``ub``, ``frozen`` and ``value``
    are arrays with one value per element. A scalar assigned to them applies to all elements.
    """

    par0 = _Elementwise()
    lb = _Elementwise()
    ub = _Elementwise()
    frozen = _Elementwise()
    value = _Elementwise()

    # Attributes that can be set with Parameter.set
    _settable = ('name','description','unit','par0','lb','ub','frozen','value','normalization','linear')

    #=======================================================================================
    #                                         Constructor
    #=======================================================================================

    #---------------------------------------------------------------------------------------
    def __init__(self, name=None, size=1, linear=False, description=None, par0=None, frozen=False, lb=-np.inf, ub=np.inf, value=None, unit=None, normalization=None):
        """
        Construct a new parameter object.

        Parameters
        ----------
        name : str, optional
            Name of the parameter.

        size : int, optional
            Number of elements of the parameter. Default is 1.

        linear : bool, optional
            Whether the model behaves linearly with respect to the parameter.
            Cannot be changed after construction. Default is False.

        description : str, optional
            Description of the parameter.

        par0 : float or array_like, optional
            Value at which to initialize the parameter at the start of a fit routine.
            Must be specified in the model or latest upon fitting.

        frozen : bool, optional
            Whether the parameter will be frozen at a specific value during a fit.
            Default is False.

        lb : float or array_like, optional
            Lower bound of the parameter. If not specified, it is assumed to be unbounded.
            Default is -inf.

        ub : float or array_like, optional
            Upper bound of the parameter. If not specified, it is assumed to be unbounded.
            Default is inf.

        value : float, optional
            Value at which the parameter will be frozen during a fit.

        unit : str, optional
            Physical unit of the parameter.

        normalization : callable, optional
            Normalization function of a linear parameter.
        """
        # Size and linearity are fixed: the model's parameter vector is laid out from them
        self._size = int(size)
        self._linear = bool(np.all(linear))
        self.name = name
        self.description = description
        self.unit = unit
        self.par0 = par0
        self.lb = lb
        self.ub = ub
        self.frozen = frozen
        self.value = value
        self.normalization = normalization
        self.linked = ()
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    @property
    def size(self):
        "Number of elements of the parameter"
        return self._size

    @property
    def linear(self):
        "Whether the model behaves linearly with respect to the parameter"
        return self._linear

    @linear.setter
    def linear(self, linear):
        if bool(np.all(linear))!=self._linear:
            raise AttributeError(f"The linearity of the parameter '{self.name}' cannot be changed.")

    @property
    def originals(self):
        "Names of the original parameters whose value this parameter gives: those linked into it, or its own name"
        return self.linked or (self.name,)

    @property
    def idx(self):
        "Deprecated: position of the parameter in the model's parameter vector"
        _warn_deprecated('Parameter.idx','Model._layout()')
        return getattr(self,'_idx',None)
    #---------------------------------------------------------------------------------------

    #=======================================================================================
    #                                         Methods
    #=======================================================================================

    #---------------------------------------------------------------------------------------
    def set(self,**attributes):
        """
        Set one or multiple attributes for a parameter. See list of attributes for a reference list.

        This method allows users to set the value of one or more attributes for a ``Parameter`` object.
        The list of attributes that can be set are the same as the attributes of the ``Parameter`` class,
        namely: ``name``, ``description``, ``unit``, ``par0``, ``lb``, ``ub``, ``frozen``, ``value`` and
        ``normalization``.

        Parameters
        ----------
        attributes : keyword/values pairs
            Pairs of keywords defining the parameter attribute and the value to be assigned.

        Examples
        --------
        Setting a parameter's start value ::

            parameter.set(par0=0.5)

        Setting both the lower bound and upper bound values ::

            parameter.set(lb=0, ub=1)

        """
        for key in attributes:
            if key not in self._settable:
                raise AttributeError(f"'{key}' is not a valid parameter attribute.")
            setattr(self,key,attributes[key])
        return
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def setas(self,parameter):
        """
        Copy all attributes from an input parameter to the current parameter.

        This method allows the user to copy all attributes from an input parameter object
        to the current parameter object. This can be useful when initializing multiple
        parameters with the same values.

        Parameters
        ----------
        parameter : ``Parameter`` object
            Model parameters from which to extract the attributes.
        """
        self.set(**_importparameter(parameter))
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def freeze(self,value):
        """
        Freeze a parameter during a fit/optimization to a given value.

        This method allows the user to freeze a parameter during optimization to a
        specific value. The parameter will remain fixed at this value during the
        optimization process, and will not be updated. This method does not affect
        model evaluation.

        Parameters
        ----------
        value : float or array_like
            Value at which to freeze the parameter during optimization. This value
            must be within the lower and upper bounds of the parameter.
        """
        if np.any(value>self.ub) or np.any(value<self.lb):
            if len(np.atleast_1d(value))>1:
                raise ValueError(f"Frozen values are outside of the bounds.")
            else:
                raise ValueError(f"Frozen value {value} is outside of the bounds {self.lb} and {self.ub}.")
        self.frozen = True
        self.value = value
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def unfreeze(self):
        """
        Release a frozen parameter's value during a fit/optimization.

        This method allows the user to release a previously frozen parameter during
        optimization. The parameter will no longer be fixed at a specific value and
        will be updated according to the optimization algorithm. This method does not
        affect model evaluation.
        """
        self.frozen = False
        self.value = None
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def copy(self):
        """
        Return a deep copy of the parameter
        """
        return deepcopy(self)
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def _renamed(self, name, suffix=''):
        """
        (Private method)

        Copy of the parameter with a new name, and a suffix added to the names of its linked parameters.
        """
        param = self.copy()
        param.name = name
        param.linked = tuple(original+suffix for original in self.linked)
        return param
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def to_dict(self):
        """
        Return a dictionary with the parameter attributes
        """
        return {
            'name': self.name,
            'size': self.size,
            'description': self.description,
            'unit': self.unit,
            'par0': self.par0,
            'lb': self.lb,
            'ub': self.ub,
            'frozen': self.frozen,
            'value': self.value,
            'linear': self.linear
        }
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    @classmethod
    def from_dict(cls, param_dict):
        """
        Create a Parameter object from a dictionary of attributes

        Parameters
        ----------
        param_dict : dict
            Dictionary containing the parameter attributes. The keys of the dictionary must be the same as the attributes of the Parameter class.

        Returns
        -------
        parameter : Parameter object
            Parameter object created from the input dictionary.
        """
        return cls(**param_dict)
    #---------------------------------------------------------------------------------------
#===================================================================================


#===================================================================================
#  Cores: evaluate the design matrix A(c, θN) of a model in the core's parameters
#===================================================================================

#-----------------------------------------------------------------------------------
def _as_design(A, Ncols):
    """
    (Private function)

    Design matrix with one column per linear parameter (``Ncols``) from the output of a model
    function, which may be a vector or the transposed matrix.
    """
    A = np.atleast_2d(A)
    if A.shape[1]!=Ncols:
        A = A.T
    return A
#-----------------------------------------------------------------------------------

#-----------------------------------------------------------------------------------
def _linear_response(A, θlin):
    """
    (Private function)

    Response y = A @ θL of a model with design matrix A. Without linear parameters, the
    design matrix is the response itself.
    """
    θlin = np.atleast_1d(np.squeeze(θlin))
    if len(θlin)==0:
        θlin = np.array([1])
    return _as_design(A,len(θlin))@θlin
#-----------------------------------------------------------------------------------

#-----------------------------------------------------------------------------------
class _Core():
    """
    (Private class)

    Core with a single design matrix: its response is y = A @ θL.
    """
    def response(self, constants, θ, θlin):
        return _linear_response(self.evaluate(constants,θ),θlin)
#-----------------------------------------------------------------------------------

#-----------------------------------------------------------------------------------
class _FunctionCore(_Core):
    """
    (Private class)

    Core of a model built from a function: evaluates the function with the constants
    inserted at their positions in its signature.
    """
    def __init__(self, fcn, positions):
        self.fcn = fcn
        self.positions = positions

    def evaluate(self, constants, θ):
        args = list(θ)
        for position,constant in sorted(zip(self.positions,constants),key=lambda entry: entry[0]):
            args.insert(position,constant)
        return self.fcn(*args)
#-----------------------------------------------------------------------------------

#-----------------------------------------------------------------------------------
class _WeightedCore(_Core):
    """
    (Private class)

    Core of a model multiplied by a non-linear weight, the last of the non-linear parameters.
    """
    def __init__(self, model):
        self.model = model

    def evaluate(self, constants, θ):
        θ = np.atleast_1d(θ)
        return θ[-1]*self.model._fcn(constants,θ[:-1])
#-----------------------------------------------------------------------------------

#-----------------------------------------------------------------------------------
class _CombinedCore():
    """
    (Private class)

    Core of models evaluated side by side, each with its own constants, non-linear and
    linear parameters (in that order in the combined vectors).

    - ``'merge'``: block-diagonal design matrix. The response is the list of the submodel responses.
    - ``'lincombine'``: design matrices side by side. The response is the sum of the submodel responses.
    """
    def __init__(self, models, mode):
        self.models = models
        self.mode = mode
        self.constants = _slices([len(model._constants) for model in models])
        self.nonlinear = _slices([model.Nnonlin for model in models])
        self.linear = _slices([model.Nlin for model in models])

    def _blocks(self, constants, θ):
        "Design matrix of each submodel"
        θ = np.atleast_1d(θ)
        return [model._design(constants[c],θ[n]) for model,c,n in zip(self.models,self.constants,self.nonlinear)]

    def evaluate(self, constants, θ):
        blocks = self._blocks(constants,θ)
        if self.mode=='lincombine':
            return np.hstack(blocks)
        # Block-diagonal matrix, filled into a preallocated dense array
        rows = _slices([A.shape[0] for A in blocks])
        A = np.zeros((rows[-1].stop,self.linear[-1].stop),dtype=np.result_type(*blocks))
        for block,row,col in zip(blocks,rows,self.linear):
            A[row,col] = block
        return A

    def response(self, constants, θ, θlin):
        if self.mode=='lincombine':
            return self.evaluate(constants,θ)@θlin
        # Each submodel is evaluated once, and its response is computed from its own block
        θlin = np.atleast_1d(θlin)
        return [A@θlin[col] for A,col in zip(self._blocks(constants,θ),self.linear)]
#-----------------------------------------------------------------------------------

#-----------------------------------------------------------------------------------
def _slices(sizes):
    "(Private function) Consecutive slices of the given sizes"
    stops = np.cumsum([0]+list(sizes)).astype(int)
    return [slice(start,stop) for start,stop in zip(stops[:-1],stops[1:])]

def _no_function(*args):
    "(Private function) Placeholder function of a model whose core is set afterwards"
    raise RuntimeError('This model has no function.')
#-----------------------------------------------------------------------------------

#-----------------------------------------------------------------------------------
def _linear_reduction(groups):
    """
    (Private function)

    Precomputes how the columns of the design matrix are combined after linking linear parameters.

    Parameters
    ----------
    groups : list
        List of lists with the indices of the columns to be summed together, one list per column of the output.

    Returns
    -------
    reduction : tuple
        ``('permute', order)`` if the columns are only reordered, and ``('sum', first, rest)``
        otherwise. ``first`` holds the first column of each group, and ``rest`` one
        ``(groups, columns)`` pair per further position within the groups, with the columns
        to add to those groups.
    """
    sizes = np.array([len(group) for group in groups])
    if np.all(sizes==1):
        return ('permute',np.array([group[0] for group in groups],dtype=int))
    first = np.array([group[0] for group in groups],dtype=int)
    rest = []
    for k in range(1,np.max(sizes)):
        selected = np.where(sizes>k)[0]
        columns = np.array([groups[g][k] for g in selected],dtype=int)
        rest.append((selected,columns))
    return ('sum',first,rest)
#-----------------------------------------------------------------------------------

#-----------------------------------------------------------------------------------
def _reduce_columns(A,reduction):
    """
    (Private function)

    Combine the columns of a design matrix as precomputed by ``_linear_reduction``: the
    columns of linked linear parameters add up. Returned in column-major order.
    """
    if reduction[0]=='permute':
        return np.asfortranarray(A[:,reduction[1]])
    # Sum the columns of each group, adding them in the order they are listed
    _,first,rest = reduction
    AT = A.T
    Areduced = AT[first]
    for groups,columns in rest:
        Areduced[groups] += AT[columns]
    return Areduced.T
#-----------------------------------------------------------------------------------

# Model attributes that a parameter of the same name replaces
_METADATA_ATTRIBUTES = ('name','description','parents')

class Model():
#===================================================================================
    r"""
    Represents a model.

    The ``Model`` class provides a way to create a new model object from a
    non-linear function. The ``Model`` class also provides access to the model
    parameters and allows them to be modified.

    The parameters are ordered with the non-linear parameters first, then the linear
    ones, each in the order they were added to the model. This is the order of the
    model's signature and of the fitted parameter vector.

    Attributes
    ----------
    <parameter_name> : :ref:`Parameter`
        Model parameter. One :ref:`Parameter` instance is assigned for each
        parameter (with name ``<parameter_name>``) in the model.
    name : string
        Name of the model, useful for rebuilding the model from a dictionary.
    description : string
        Description of the model.
    signature : list of strings
        Call signature (keyword arguments in order) of the model.
    Nnonlin : int scalar
        Number of non-linear parameters in the model.
    Nlin : int scalar
        Number of linear parameters in the model.
    Nparam : int scalar
        Number of parameters in the model.
    relations : dict
        Parameters removed by ``relate``: the function giving each one's value and the names
        of the parameters it takes.
    """

    #=======================================================================================
    #                                         Constructor
    #=======================================================================================

    #---------------------------------------------------------------------------------------
    def __init__(self,nonlinfcn,constants=None,signature=None):
        """
        Construct a new model from a non-linear function.

        Parameters
        ----------

        nonlinfcn : callable
            Function that takes a set of non-linear parameters and
            returns either the full model response or the design matrix
            of the model response. A parameter will be added to the new model for each
            input argument defined in the function signature.

        constants : string or list thereof, optional
            Names of the arguments taken by the ``nonlinfcn`` function to be defined as
            constants. These will not be added as parameters to the new model.

        signature : list of strings, optional
            Signature of the ``nonlinfcn`` function to manually specify the names
            of the input arguments. For internal use (mostly).

        Returns
        -------

        model : ``Model`` object
            Model object instance that takes the parameters defined for ``nonlinfcn``
            and returns the output of ``nonlinfcn``.

        """
        # Check if nonlinfcn is callable and create a wrapper function if it's not
        if not callable(nonlinfcn):
            Amatrix = nonlinfcn.copy()
            nonlinfcn = lambda *_: Amatrix
        # Check if signature is specified, and if not use the function's signature
        if signature is None:
            signature = inspect.getfullargspec(nonlinfcn).args
        signature = list(signature)
        if constants is None:
            constants = []
        elif not isinstance(constants,list):
            constants = [constants]

        self.description = None
        self.name = None
        self.parents = None
        # Constants, in the order they are passed to the model function, with their positions in its signature
        self._constants = [(argname,signature.index(argname)) for argname in constants if argname in signature]
        # Evaluates the design matrix from the constants and the core's non-linear parameters
        self._core = _FunctionCore(nonlinfcn,[position for _,position in self._constants])
        # Parameters, each list in the order they were added
        self._nonlin = [Parameter(name=argname) for argname in signature if argname not in constants]
        self._lin = []
        # Steps giving the core's non-linear parameters from the model's, applied in order:
        # ('take', indices) selects and repeats elements, ('relate', function, arguments, position)
        # inserts a related parameter
        self._expand = []
        # Model linear parameter giving the value of each linear parameter of the core
        # (None if they are the same), and how the design-matrix columns are combined for it
        self._lingroups = None
        self._linreduction = None
        # Parameters removed by relate: name -> (function, argument names, original names), in relate order
        self._relations = {}
        # Models whose parameters are named as this model's and follow its renames and links
        # (e.g. the background model of a dipolar model)
        self._attached = {}
        self._update()
    #---------------------------------------------------------------------------------------

    #=======================================================================================
    #                                 Parameter bookkeeping
    #=======================================================================================

    #---------------------------------------------------------------------------------------
    def _update(self):
        """
        (Private method)

        Recompute everything derived from the parameter lists: call after changing them.
        """
        params = self._nonlin + self._lin
        self.__dict__['_params'] = {param.name: param for param in params}
        if len(self._params)!=len(params):
            raise KeyError('The model parameters must have different names.')
        # A parameter takes the place of a metadata attribute with the same name
        for name in _METADATA_ATTRIBUTES:
            if name in self._params:
                self.__dict__.pop(name,None)
        # Position of each parameter in the parameter vector
        self._positions = dict(zip(self._params,_slices([param.size for param in params])))
        for name,position in self._positions.items():
            param = self._params[name]
            param._idx = position.start if param.size==1 else np.arange(position.start,position.stop)
        self._Nnonlin = len(self._nonlin)
        self._Nlin = sum(param.size for param in self._lin)
        # Call signature: the parameters in vector order, with the constants at their positions
        signature = list(self._positions)
        for argname,position in sorted(self._constants,key=lambda constant: constant[1]):
            signature.insert(position,argname)
        self._signature = signature
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def _set_lingroups(self, groups):
        """
        (Private method)

        Set the model linear parameter that gives the value of each linear parameter of the core.
        """
        if groups is None or np.array_equal(groups,np.arange(self.Nlin)):
            self._lingroups,self._linreduction = None,None
            return
        self._lingroups = np.asarray(groups,dtype=int)
        columns = [np.where(self._lingroups==n)[0].tolist() for n in range(self.Nlin)]
        # (Identical groups are handled above, so the columns are always reordered or summed)
        self._linreduction = _linear_reduction(columns)
    #---------------------------------------------------------------------------------------

    #--------------------------------------------------------------------------------
    def __getattr__(self, attr):
        """
        Called only when normal attribute lookup fails: get a model parameter or attached
        model by its name, or raise an ``AttributeError`` that suggests similar names.
        """
        # Private attributes are never parameters (this also avoids recursion during unpickling)
        if attr.startswith('_'):
            raise AttributeError(f"The model has no attribute '{attr}'.")
        params = self.__dict__.get('_params',{})
        if attr in params:
            return params[attr]
        attached = self.__dict__.get('_attached',{})
        if attr in attached:
            return attached[attr]
        errstr = f"The model has no attribute '{attr}'."
        proposal = difflib.get_close_matches(attr, list(params) + list(self.__dict__))
        if len(proposal)>0:
            errstr += f' \n Did you mean: {proposal} ?'
        raise AttributeError(errstr)
    #--------------------------------------------------------------------------------

    #--------------------------------------------------------------------------------
    def __setattr__(self, attr, value):
        # Parameters are changed through their attributes, never replaced
        if attr in self.__dict__.get('_params',{}):
            raise AttributeError(f"'{attr}' is a parameter of the model. Change its attributes with model.{attr}.set(...) instead.")
        # Assigning an attached model (e.g. model.Bmodel = ...) replaces it, so the new one keeps
        # following the model's renames and links. Assigning None removes it.
        if attr in self.__dict__.get('_attached',{}):
            if value is None:
                del self._attached[attr]
            elif isinstance(value,Model):
                self._attached[attr] = value
            else:
                raise TypeError(f"'{attr}' must be a Model object or None.")
            return
        super().__setattr__(attr,value)
    #--------------------------------------------------------------------------------

    #--------------------------------------------------------------------------------
    def __dir__(self):
        return list(super().__dir__()) + list(self._params) + list(self._attached)
    #--------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def _attach(self, name, model):
        """
        (Private method)

        Attach a model whose parameters are named as this model's, such as the background
        model of a dipolar model. It is available as ``model.<name>`` and follows the renames
        and links of this model's parameters.
        """
        self._attached[name] = model
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def _order(self):
        """
        (Private method)

        Names of the parameters in vector order: the non-linear parameters, then the linear
        ones, each in the order they were added to the model.
        """
        return list(self._positions)
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def _layout(self):
        """
        (Private method)

        Position of each parameter in the parameter vector (non-linear parameters first, then
        the linear ones), which is also the fitted parameter vector.

        Returns
        -------
        layout : dict
            Slice of the parameter vector for each parameter name, in vector order.
        """
        return dict(self._positions)
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def _vector(self,attribute):
        """
        (Private method)

        Get a parameter attribute for all elements of the parameter vector, in vector order.

        Parameters
        ----------
        attribute : str
            Name of the parameter attribute (e.g. ``'lb'``).

        Returns
        -------
        vector : ndarray
            Attribute of all parameter elements, in vector order.
        """
        vectors = []
        for param in self._nonlin + self._lin:
            value = np.atleast_1d(getattr(param,attribute))
            # A scalar attribute of a vector parameter (e.g. its unit) applies to all its elements
            if len(value)==1 and param.size>1:
                value = np.repeat(value,param.size)
            vectors.append(value)
        if len(vectors)==0:
            return np.array([])
        return np.concatenate(vectors)
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    @property
    def Nparam(self):
        "Number of parameters (elements of the parameter vector) in the model"
        return self._Nnonlin + self._Nlin

    @property
    def Nnonlin(self):
        "Number of non-linear parameters in the model"
        return self._Nnonlin

    @property
    def Nlin(self):
        "Number of linear parameters (elements of the linear parameter vector) in the model"
        return self._Nlin

    @property
    def signature(self):
        "Names of the model arguments in call order: the parameters in vector order, with the constants at their positions"
        return list(self._signature)

    @property
    def relations(self):
        "Parameters removed by ``relate``: name -> (function, names of the parameters it takes)"
        return {name: (function,argnames) for name,(function,argnames,_) in self._relations.items()}
    #---------------------------------------------------------------------------------------

    #-----------------------------------------------------------------------------
    def _getparamuq(self,uq_full,paramidx):
        """
        (Private method)

        Get the uncertainty quantification of an individual parameter.

        Parameters
        ----------
        paramidx : int or array_like
            Indices of the parameter in the fitted parameter vector.
        uq_full : UQResult
            Result of a full uncertainty quantification on the fitted parameter vector.

        Returns
        -------
        param_uq : UQResult
            Result of the uncertainty quantification for the selected parameter.
        """
        # Create a subset model that only includes the selected parameter
        subset_model = lambda x: x[paramidx]

        # Get the bounds and freezing of the selected parameter
        param_lb = self._vector('lb')[paramidx]
        param_ub = self._vector('ub')[paramidx]
        frozen = self._vector('frozen')[paramidx]

        # If the parameter is frozen, return a void UQResult
        if np.all(frozen):
            param_uq = UQResult('void')
        else:
            # Propagate the full UQ through the subset model
            if uq_full.type=='moment':
                # The Jacobian of the selection is the selection matrix: no finite differences needed
                selection = np.eye(len(uq_full.mean))[paramidx]
                param_uq = uq_full.propagate(subset_model,lb=param_lb, ub=param_ub, jacobian=selection)
            elif uq_full.type=='bootstrap':
                param_uq = UQResult('bootstrap',data=uq_full.samples[:,paramidx],lb=param_lb, ub=param_ub)
            else:
                param_uq = UQResult('void')
        return param_uq
    #-----------------------------------------------------------------------------

    #-----------------------------------------------------------------------------
    def _error_if_already_exists(self, key, reuse=()):
        """
        (Private method)

        Check if the model has a parameter or attribute with a given name, or an original
        parameter (linked or related) with that name. The metadata attributes (name,
        description, parents) do not count: a parameter may take their name.

        Parameters
        ----------
        key : string
            Name to check.
        reuse : tuple of strings, optional
            Parameters whose original names the key may take (a parameter renamed or
            linked under one of its own original names).

        Raises
        ------
        KeyError
            If the name is already in use in the model.
        """
        if key in self._params or (key not in _METADATA_ATTRIBUTES and hasattr(self, key)):
            raise KeyError(f'The model already has a "{key}" parameter.')
        # The original parameters must keep distinct names (see original_values)
        originals = {original for name,param in self._params.items() if name not in reuse for original in param.linked}
        for name,(_,_,dependents) in self._relations.items():
            originals.update((name,*dependents))
        if key in originals:
            raise KeyError(f'The model already has a linked or related "{key}" parameter.')
    #-----------------------------------------------------------------------------

    #-----------------------------------------------------------------------------
    def _derive(self):
        """
        (Private method)

        Copy of the model with its own parameters and attached models, sharing its core.
        """
        newmodel = self.__class__.__new__(self.__class__)
        newmodel.__dict__.update(self.__dict__)
        newmodel.__dict__.update(
            _nonlin = [param.copy() for param in self._nonlin],
            _lin = [param.copy() for param in self._lin],
            _expand = list(self._expand),
            _relations = dict(self._relations),
            _attached = {name: model._derive() for name,model in self._attached.items()},
        )
        newmodel._update()
        return newmodel
    #-----------------------------------------------------------------------------

    #=======================================================================================
    #                              Deprecated internal interface
    #=======================================================================================

    #---------------------------------------------------------------------------------------
    def _parameter_list(self, order='alphabetical'):
        "Deprecated: names of the parameters, sorted alphabetically or in vector order"
        _warn_deprecated('Model._parameter_list()','Model._order()')
        if order=='alphabetical':
            return sorted(self._params)
        elif order=='vector':
            return self._order()
        raise KeyError("The 'order' argument muse be either 'alphabetical' or 'vector'.")

    @property
    def _constantsInfo(self):
        "Deprecated: names and signature positions of the constants"
        _warn_deprecated('Model._constantsInfo','Model._constants')
        signature = self.signature
        return [{'argkey':argname,'argidx':signature.index(argname)} for argname,_ in self._constants]

    @property
    def nonlinmodel(self):
        "Deprecated: non-linear part of the model, called with the constants followed by the non-linear parameters"
        _warn_deprecated('Model.nonlinmodel','Model._fcn(constants, θ)')
        Nconstants = len(self._constants)
        return lambda *args: self._fcn(args[:Nconstants],args[Nconstants:])

    def _getvector(self,attribute):
        "Deprecated: parameter attribute for all elements of the parameter vector"
        _warn_deprecated('Model._getvector()','Model._vector()')
        return self._vector(attribute)

    def _getfitvector(self,attribute):
        "Deprecated: parameter attribute in fitted parameter vector order"
        _warn_deprecated('Model._getfitvector()','Model._vector()')
        return self._vector(attribute)

    def _vecsort(self,paramlist):
        "Deprecated: vectors are now always in vector order"
        _warn_deprecated('Model._vecsort()','Model._vector()')
        return np.atleast_1d(paramlist)

    def _split_linear(self,variable):
        "Deprecated: split a vector into its linear and non-linear parts"
        _warn_deprecated('Model._split_linear()','Model._layout()')
        variable = np.atleast_1d(variable)
        return variable[self.Nnonlin:], variable[:self.Nnonlin]

    def _merge_linear(self,variable_nonlin,variable_lin):
        "Deprecated: merge the non-linear and linear parts of a vector"
        _warn_deprecated('Model._merge_linear()','Model._layout()')
        return np.concatenate([np.atleast_1d(variable_nonlin),np.atleast_1d(variable_lin)])
    #---------------------------------------------------------------------------------------

    #=======================================================================================
    #                                       Evaluation
    #=======================================================================================

    #---------------------------------------------------------------------------------------
    def _expand_nonlinear(self,θ):
        """
        (Private method)

        Non-linear parameters of the core from those of the model.
        """
        if not self._expand:
            return θ
        θ = np.atleast_1d(θ)
        for step in self._expand:
            if step[0]=='take':
                θ = θ[step[1]]
            else:
                # Related parameter: inserted at its position, with the value of its function
                _,function,arguments,position = step
                θ = θ.astype(float)
                θ = np.insert(θ,position,function(*θ[arguments]))
        return θ
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def _fcn(self,constants,θ):
        """
        (Private method)

        Model function: the design matrix A(c, θN) for the constants and the non-linear
        parameters in vector order, with one column per linear parameter of the model. This is
        the function that is fitted.
        """
        A = self._core.evaluate(constants,self._expand_nonlinear(θ))
        if self._linreduction is None:
            return A
        # The columns of linked linear parameters add up
        return _reduce_columns(_as_design(A,len(self._lingroups)),self._linreduction)
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def _design(self,constants,θ):
        """
        (Private method)

        Design matrix as a matrix with one column per linear parameter (one column without
        linear parameters).
        """
        return _as_design(self._fcn(constants,θ),max(self.Nlin,1))
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def _response(self,constants,θ):
        """
        (Private method)

        Response of the model for the constants and the parameter vector.
        """
        θ = np.atleast_1d(θ)
        θnonlin,θlin = θ[:self.Nnonlin],θ[self.Nnonlin:]
        if self._lingroups is not None:
            θlin = θlin[self._lingroups]
        return self._core.response(constants,self._expand_nonlinear(θnonlin),θlin)
    #---------------------------------------------------------------------------------------

    #=======================================================================================
    #                                         Methods
    #=======================================================================================

    #---------------------------------------------------------------------------------------
    def addnonlinear(self, key, lb=-np.inf, ub=np.inf, par0=None, name=None, unit=None, description=None):
        """
        Add a new non-linear parameter (:ref:`Parameter` object) to the model.

        Parameters
        ----------
        key : string
            Identifier of the parameter. This name will be used to refer
            to the parameter in the model.

        lb : float or array_like, optional
            Lower bound of the parameter. If not specified, it is set to ``-np.inf``.

        ub : float or array_like, optional
            Upper bound of the parameter. If not specified, it is set to ``+np.inf``.

        par0 : float, optional
            Start value of the parameter in a fit.

        description : string, optional
            Description of the parameter.

        unit : string, optional
            Physical unit of the parameter.

        Raises
        ------
        KeyError
            If the name is already in use: as a parameter, or as an original (linked or
            related) parameter.
        """
        self._error_if_already_exists(key)
        # The new parameter comes last among the non-linear parameters, and the core does not depend on it
        self._expand.insert(0,('take',np.arange(self.Nnonlin)))
        self._nonlin.append(Parameter(name=key, linear=False, par0=par0, lb=lb, ub=ub, unit=unit, description=description))
        self._update()
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def rename_parameter(self, old, new):
        """
        Rename a parameter in the model.

        This method renames a parameter in the model. If the
        old parameter name does not exist, or the new one is already
        in use, a ``KeyError`` is raised.

        Parameters
        ----------
        old : string
            Old parameter name.
        new : string
            New parameter name.

        Raises
        ------
        KeyError
            If the model has no parameter ``old``, or if ``new`` is already in use: as a
            parameter, or as an original (linked or related) parameter. A linked parameter may
            take one of its own original names.
        """
        # Check if the old parameter exists in the model
        if old not in self._params:
            raise KeyError(f'The model does not have a "{old}" parameter.')
        self._error_if_already_exists(new, reuse=(old,))
        # Attached models must be renamed too: check them before changing anything, so the
        # rename happens on all models or on none
        attached = [model for model in self._attached.values() if old in model._params]
        for model in attached:
            model._error_if_already_exists(new, reuse=(old,))
        param = self._params[old]
        param.name = new
        # Relations taking the parameter take it under its new name, unless its old name
        # remains one of its original names (after a link)
        if old not in param.linked:
            rename = lambda names: tuple(new if name==old else name for name in names)
            self._relations = {name: (function,rename(argnames),rename(originals))
                               for name,(function,argnames,originals) in self._relations.items()}
        self._update()
        for model in attached:
            model.rename_parameter(old, new)
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def addlinear(self, name, vec=1, normalization=None, lb=-np.inf, ub=np.inf, par0=None, unit=None, description=None):
        """
        Add a new linear parameter (:ref:`Parameter` object) to the model.

        Parameters
        ----------
        name : string
            Identifier of the parameter. This name will be used to refer
            to the parameter in the model.

        vec : int scalar, optional
            Number of elements in the parameter. If ``vec>1`` then the parameter will represent a
            vector of linear parameters of length ``vec``. By default, a scalar parameter is defined.

        normalization : callable, optional
            Normalization function of the parameter. If specified, upon fitting the parameter will be normalized and
            an the normalization factor will be reported separately. Does not add an additional normalization factor parameter.
            Must be function taking the parameter and returning the normalized parameter.

        lb : float or array_like, optional
            Lower bound of the parameter. For vectorized parameters, must be a
            vector with ``vec`` elements. If not specified, it is set to ``-np.inf``.

        ub : float or array_like, optional
            Upper bound of the parameter. For vectorized parameters, must be a
            vector with ``vec`` elements.  If not specified, it is set to ``+np.inf``.

        par0 : float or array_like, optional
            Start value of the parameter in a fit.

        description : string, optional
            Description of the parameter.

        unit : string, optional
            Physical unit of the parameter.

        Raises
        ------
        KeyError
            If the name is already in use: as a parameter, or as an original (linked or
            related) parameter.
        """
        # Check if the normalization function is valid
        if normalization is not None and not callable(normalization):
            raise TypeError('The normalization function must be a callable function.')
        self._error_if_already_exists(name)
        Nlin = self.Nlin
        self._lin.append(Parameter(name=name, size=vec, linear=True, par0=par0, lb=lb, ub=ub, unit=unit, description=description, normalization=normalization))
        self._update()
        # The new parameter gives the new columns of the core's design matrix
        if self._lingroups is not None:
            self._set_lingroups(np.concatenate([self._lingroups,np.arange(Nlin,self.Nlin)]))
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def __call__(self,*args,**kargs):
        """
        Evaluate the model for a given set of parameters.

        Takes the constant variables and (non-linear and linear) parameter
        variables as positional or keyword arguments and evaluates the model.

        Parameters
        ----------
        args :
            Positional arguments representing the constant and parameter variables in the model.

        kargs :
            Keyword arguments representing the constant and parameter variables in the model.

        Returns
        -------
        y : ndarray
            The output of the model for the given set of parameters.

        """
        signature = self._signature
        # Check that the correct number of arguments have been specified
        if (len(args)+len(kargs))!=len(signature):
            raise SyntaxError(f'The model requires {len(signature)} arguments, but {len(args)+len(kargs)} have been specified.')

        # Positional arguments follow the signature, the others are given as keyword arguments
        values = dict(zip(signature,args))
        for key in kargs:
            if key in values:
                raise SyntaxError(f'The parameter "{key}" has been specified twice.')
            if key not in signature:
                errstr = f'The argument \"{key}\" is not part of the model signature.'
                proposal = difflib.get_close_matches(key, self._order())
                if len(proposal)>0:
                    errstr += f' \n\t\tDid you mean: {proposal}?'
                raise AttributeError(errstr)
            values[key] = kargs[key]
        for argname in signature:
            if argname not in values:
                raise KeyError(f'The parameter "{argname}" has not been specified.')

        constants = [np.atleast_1d(values[argname]) for argname,_ in self._constants]
        # Concatenate all parameters into a single vector
        θ = np.concatenate([np.atleast_1d(values[name]) for name in self._positions]) if self._positions else np.array([])

        # Check that all parameters have been passed
        if len(θ)!=self.Nparam:
            raise SyntaxError(f'The model requires {self.Nparam} parameters, but {len(θ)} were specified.')

        return self._response(constants,θ)
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def original_values(self, **values):
        """
        Values of the original parameters of the model, before linking and relating parameters.

        A linked parameter gives the value of all the parameters linked into it, and the value
        of a related parameter is computed from its function.

        Parameters
        ----------
        values : keyword/value pairs
            Values of all the parameters of the model, by name.

        Returns
        -------
        originals : dict
            Values of the original parameters, by name.

        Examples
        --------
        Values of the parameters of ``dd_gauss2`` after linking its widths ::

            model = dl.link(dl.dd_gauss2, std=['std1','std2'])
            model.original_values(mean1=3, mean2=5, std=0.3, amp1=1, amp2=0.5)
            # {'mean1': 3, 'mean2': 5, 'std1': 0.3, 'std2': 0.3, 'amp1': 1, 'amp2': 0.5}
        """
        originals = {}
        for name,param in self._params.items():
            for original in param.originals:
                originals[original] = values[name]
        known = {**values, **originals}
        # The function of the last relation takes only model parameters: compute it first
        for function,argnames,dependents in reversed(list(self._relations.values())):
            value = function(*[known[argname] for argname in argnames])
            for original in dependents:
                known[original] = originals[original] = value
        return originals
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def getmetadata(self):
        """
        Utility function to quickly request all metadata attributes of the model in vector form.
        All elements are sorted according to the model function signature.

        Returns
        -------
        metadata : dict
            Dictionary containing all the model's metadata in ordered vectors. The model keys
            correspond to the model attributes, e.g. ``metadata['lb']`` corresponds to the model's
            parameters lower boundaries.
        """
        return {
            'names': self._order(),
            'ub' : self._vector('ub'),
            'lb' : self._vector('lb'),
            'par0' : self._vector('par0'),
            'frozen' : self._vector('frozen'),
            'linear' : self._vector('linear'),
            'values' : self._vector('value'),
            'units' : self._vector('unit'),
            }
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def _parameter_table(self):
        """
        (Private method)

        Construct a parameter table for the model that describes each of the model's
        parameters, followed by its linked and related parameters.

        Returns
        -------
        table : str
            Formatted string representation of the model's parameter table.
        """

        # Get the description and signature of the model
        string = inspect.cleandoc(f"""
    Description: {self.description}
    Signature: ({', '.join(self.signature)})
    Constants: [{', '.join([argname for argname,_ in self._constants])}]
    Parameter Table:
    """)
        string += '\n'
        table = []
        # Add the table header to the list
        table.append(['Name','Lower','Start','Upper','Type','Frozen','Unit','Description'])
        # Alignment for the table columns
        alignment = ['<','^','^','^','^','^','^','<']
        # Get a list of the model's parameters, in vector order
        for paramname in self._order():
            param = self._params[paramname]
            # Build strings with the parameter's metadata
            lb_str = f'{np.atleast_1d(param.lb)[0]:5.3g}'
            ub_str = f'{np.atleast_1d(param.ub)[0]:5.3g}'
            par0_str = f'{np.atleast_1d(param.par0)[0]:5.3g}' if np.atleast_1d(param.par0)[0] is not None else "-"
            linear_str = "linear" if param.linear else "nonlin"
            frozen_str = f'{np.atleast_1d(param.value)[0]:5.3g}' if np.all(param.frozen) else "No"
            unit_str = str(param.unit)
            desc_str = str(param.description)

            # Add the parameter's information to the table
            table.append([paramname,lb_str,par0_str,ub_str,linear_str,frozen_str,unit_str,desc_str])

        # Convert the table list to a formatted string
        string += formatted_table(table,alignment)

        # Original parameters that were linked or related
        links = [f'{name} <- {", ".join(param.linked)}' for name,param in self._params.items() if param.linked]
        if links:
            string += '\nLinked parameters:\n' + '\n'.join(f'    {link}' for link in links)
        if self._relations:
            string += '\nRelated parameters:\n' + '\n'.join(f'    {name} = f({", ".join(argnames)})' for name,(_,argnames,_) in self._relations.items())
        return string
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def __str__(self):
        """
        Return a string representation of the model's parameters and their values.
        """
        return self._parameter_table()
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def copy(self):
        """
        Return a deep copy of the model
        """
        return deepcopy(self)
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def __copy__(self):
        """
        Return a copy of the model with its own parameters, sharing the model function
        and other attributes with the original. Parameters can be added to or changed
        in the copy without changing the original.
        """
        return self._derive()
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def to_dict(self):
        """
        Convert the model to a dictionary representation.

        Returns
        -------
        model_dict : dict
            Dictionary representation of the model, containing all the information about the model's parameters and their values.
        """
        # Create a dictionary with the model's metadata
        model_dict = {
            'description': self.description,
            'signature': self.signature,
            'constants': [argname for argname,_ in self._constants],
            'parameters': []
        }
        # Add each parameter's information to the dictionary, one entry per parameter
        # (vector parameters keep their attributes as arrays)
        for name in self._order():
            param = self._params[name]
            model_dict['parameters'].append({'name': name, **_importparameter(param), 'linear': param.linear})
        return model_dict
    #---------------------------------------------------------------------------------------

    #---------------------------------------------------------------------------------------
    def set_parameters_from_dict(self, model_dict):
        """
        Set the parameter attributes (bounds, start values, frozen values, units and descriptions)
        from a dictionary representation of a model, as returned by ``to_dict``.

        A model cannot be rebuilt from a dictionary, because the dictionary does not contain the
        model function. Instead, construct the model and then apply the saved parameter settings.

        Parameters
        ----------
        model_dict : dict
            Dictionary representation of a model with the same parameters, as returned by ``to_dict``.
        """
        # Check all parameters before changing any of them
        for entry in model_dict['parameters']:
            if entry['name'] not in self._params:
                raise KeyError(f'The model does not have a "{entry["name"]}" parameter.')
        for entry in model_dict['parameters']:
            param = self._params[entry['name']]
            param.set(**{key: entry[key] for key in ['lb','ub','par0','unit','description'] if key in entry})
            if 'frozen' in entry:
                value = entry.get('value')
                # Dictionaries without frozen values froze the parameters at their start values
                if np.any(entry['frozen']) and value is None:
                    value = entry['par0']
                param.set(frozen=entry['frozen'], value=value)
        if 'description' in model_dict:
            self.description = model_dict['description']
    #---------------------------------------------------------------------------------------
#===================================================================================

#==============================================================================
class Penalty():
    r"""Represents a penalty term of the objective function.

    Attributes
    ----------
    weight : ``Parameter`` instance
        Penalty weight parameter (a ``Parameter`` object instance, whose ``par0``
        is not used).
    description : string
        Description of the penalty.
    selection : string
        Name of the selection functional for the penalty weight optimization.

    """
    #--------------------------------------------------------------------------
    def __init__(self,penaltyfcn,selection,description=None,signature=None):
        r"""
        Construct a new penalty object.

        Parameters
        ----------
        penaltyfcn : callable
            Function that takes a set of parameters and returns a vector that
            will internally be squared and appended to the least-squares
            residual vector. The names of the arguments defined in the function
            signature must match the names of the parameter in the model used along
            the penalty.

        selection : string
            Selection functional for the outer optimization of the penalty weight.

            - ``'aic'`` - Akaike information criterion
            - ``'bic'`` - Bayesian information criterion
            - ``'aicc'`` - COrrected Akaike information criterion
            - ``'icc'`` - Informational complexity criterion

        description : string, optional
            Description of the penalty.

        signature : list of strings
            Signature of the ``penaltyfcn`` function to manually specify the names
            of the input arguments. For internal use (mostly).

        """
        #-------------------------------------------------------------------------------
        def selectionfunctional(fitfcn,y,sigma,log10weight):
            """
            (Private function)

            Calculate the selection functional used to find the optimal penalty weight.

            Parameters
            ----------
            fitfcn : callable
                Function that performs the fit to the data.
            y : array_like
                Data to fit the model to.
            sigma : array_like
                Standard deviation of the data.
            log10weight : float
                Penalty weight in logarithmic scale.

            Returns
            -------
            selection_functional : float
                Value of the selection functional calculated using the data, the standard deviation,
                the fit function and the penalty weight.
            """
            # Penalty weight: linear-scale -> log-scale
            weight = 10**log10weight
            self._weight_value = weight
            # Run the fit
            fitresult = fitfcn(weight)

            # AIC, AICc and BIC are computed by the fit
            if selection!='icc':
                return fitresult.stats[selection]

            yfit = fitresult.model
            if isinstance(yfit,list):
                yfit = np.concatenate(yfit)

            # Covariance matrix of the non-linear parameters, relative to their values
            fitpars = fitresult.nonlin + np.finfo(float).eps
            covmat = fitresult.nonlinUncert.covmat + np.finfo(float).eps
            covmat = covmat/(fitpars[np.newaxis,:]*fitpars[:,np.newaxis])

            # Informational complexity criterion (ICC): chi-square plus a complexity term
            icc = np.sum((y - yfit)**2/sigma**2)
            if not np.all(covmat==0):
                icc += np.sum(np.log(np.diag(covmat))) + np.linalg.slogdet(covmat)[1]
            return icc
        #-------------------------------------------------------------------------------

        # Set the weighted penalty function
        self.penaltyfcn = lambda weight,*args: weight*penaltyfcn(*args)
        # Set the selection functional
        self.selectionfcn = selectionfunctional
        self.selection = selection
        # Prepare empty attributes
        self.description = description

        # Get the penalty signature
        self.signature = signature if signature is not None else inspect.getfullargspec(penaltyfcn).args

        # Create parameter object for the penalty weight
        self.weight = Parameter(name='weight', lb=np.finfo(float).eps)
    #--------------------------------------------------------------------------

    #--------------------------------------------------------------------------
    def optimize(self,fitfcn,y,sigma):
        r"""
        Optimize the penalty weight.

        Parameters
        ----------
        fitfcn : callable
            Fit function taking a penalty weight value. Must return
            a :ref:`FitResult` object.
        y : array_like
            Dataset being fitted
        sigma : scalar
            Estimated noise level (standard deviation).

        Returns
        -------
        fit : :ref:`FitResult`
            Fit at the optimized penalty weight.
        weightopt : scalar
            Optimized penalty weight.
        """
        # Fits evaluated during the search, by penalty weight
        fits = {}
        def fitfcn_stored(weight):
            fits[weight] = fitfcn(weight)
            return fits[weight]

        if not self.weight.frozen:
            # Extract optimization range from model penalty
            searchrange = np.array([np.log10(self.weight.lb), np.log10(self.weight.ub)])
            searchrange[np.isinf(searchrange)] = 20
            # Construct the selection functional
            selectionFunctional = lambda log10weight: self.selectionfcn(fitfcn_stored,y,sigma,log10weight)

            # Minimization of the selection functional
            log10optweight = fminbound(selectionFunctional,*searchrange, xtol=0.1)

            # Logscale -> linear-scale
            optweight = 10**log10optweight
        else:
            optweight = self.weight.value
        self._weight_value = optweight

        # Update optimized value to object
        self.optweight = optweight

        # Get the fit result: the search has already evaluated the optimum (fminbound returns
        # the best point it evaluated), otherwise run the fit
        fitresult = fits[optweight] if optweight in fits else fitfcn(optweight)
        return fitresult,optweight
    #--------------------------------------------------------------------------
#==============================================================================


# ---------------------------------------------------------------------
def _importparameter(parameter):
    """
    (Private function)

    Import relevant information from a parameter object.

    This method extracts the lower and upper bounds (``lb``, ``ub``), initial value
    (``par0``), description, unit, frozen state, and current value of the input
    parameter object, and returns them as a dictionary.

    Parameters
    ----------
    parameter : ``Parameter`` object
        The parameter object whose information is to be extracted.

    Returns
    -------
    parameter_info : dict
        A dictionary containing the extracted information of the input
        parameter object.

    """
    return {key: getattr(parameter,key) for key in ('lb','ub','par0','description','unit','frozen','value')}
# ---------------------------------------------------------------------

# ==============================================================================
def link(model,**links):
    """
    Link parameters together in a model to create equality relationships
    between parameters.

    Link different sets of parameters to single parameters in a model, such that
    the values of the linked parameters are all equal to the value of those
    single parameters. The linked parameters are removed from the model and
    only the single parameters remain. Each of them records the names of the
    parameters linked into it in its ``linked`` attribute.

    Parameters
    ----------
    model : :ref:`Model`
        Model object.

    links : keyword-argument pairs
        Keyword-argument pairs, where the arguments must be lists of model parameter names.
        The corresponding model parameter will be assigned to new parameter whose name is given
        by the keyword name. For example::

            newmodel = link(model,parC = ['parA','parB'])

        will return a new model where the values of ``parA`` and ``parB`` will be given by the
        new model parameter ``parC``, and ``newmodel.parC.linked`` is ``('parA','parB')``.

    Returns
    -------
    newmodel : :ref:`Model`
        New model object without the linked parameter and with the newly defined parameters.

    Raises
    ------
    KeyError
        If a parameter to link is not in the model, or if the new name is already in use: as a
        parameter, or as an original (linked or related) parameter. The new name may be one of
        the linked parameters or of their original names.
    """
    if not isinstance(model,Model):
        raise TypeError('The first argument must be a Model object.')
    newmodel = model._derive()
    # Perform the linking, one by one
    for link_newname in links:
        names = list(links[link_newname])
        for parname in names:
            if parname not in newmodel._params:
                raise KeyError(f'The model does not have a "{parname}" parameter.')
        if len(set(names))!=len(names):
            raise ValueError(f'The parameters linked to "{link_newname}" must be different.')
        # The new name may reuse one of the linked parameters or of their original names, but no other one
        if link_newname not in names:
            newmodel._error_if_already_exists(link_newname, reuse=names)
        _linkparameters(newmodel,names,link_newname)

    # Link the attached models (e.g. the background model of a dipolar model) with their
    # parameters among the linked ones, so that their parameter names stay those of the model
    for key,attached in model._attached.items():
        parameters = list(attached._params)
        attached_links = {}
        for newname in links:
            names = [name for name in links[newname] if name in parameters]
            if len(names)>0:
                attached_links[newname] = names
                # Later links may refer to the new name
                parameters = [name for name in parameters if name not in names] + [newname]
        if len(attached_links)>0:
            newmodel._attached[key] = link(attached,**attached_links)
    return newmodel
#==============================================================================================

# ---------------------------------------------------------------------
def _linkparameters(model,names,newname):
    """
    (Private function)

    Link parameters together in a model, in place: the first parameter is kept and takes
    the new name, and the others are removed and take its value.
    """
    params = [model._params[name] for name in names]
    kept = params[0]
    for param in params[1:]:
        if param.linear!=kept.linear or param.size!=kept.size:
            raise TypeError(f'The parameters "{kept.name}" and "{param.name}" cannot be linked: they must both be linear or both non-linear, and have the same size.')

    # Positions in the parameter vector before linking
    layout,Nnonlin = model._layout(),model.Nnonlin
    group = model._lin if kept.linear else model._nonlin
    group[:] = [param for param in group if param is kept or all(param is not p for p in params)]
    # The kept parameter stands for all the original parameters linked into it
    kept.linked = tuple(original for param in params for original in param.originals)
    kept.name = newname
    model._update()

    # Each element of the old parameter vector takes the value of an element of the new one
    mapping = np.zeros(sum(position.stop-position.start for position in layout.values()),dtype=int)
    for name,position in layout.items():
        newposition = model._positions[newname if name in names else name]
        mapping[position] = np.arange(newposition.start,newposition.stop)
    model._expand.insert(0,('take',mapping[:Nnonlin]))
    # Model linear parameter of each linear parameter of the core
    mapping_linear = mapping[Nnonlin:] - model.Nnonlin
    if model._lingroups is not None:
        mapping_linear = mapping_linear[model._lingroups]
    model._set_lingroups(mapping_linear)
# ---------------------------------------------------------------------

#==============================================================================================
def relate(model,**functions):
    """
    Create functional relationships between model parameters.

    Parameters
    ----------
    model : :ref:`Model`
        Model object.
    functions : keyword-callable pairs
        Functions describing the relationship between parameters. The keyword represents the parameter
        which will be funtionalized. The keyword argument must be a callable function taking a number
        of model parameters (names must match any of the model parameter names) as input and returning
        the value to be assigned to the functionalized parameter. For example::

            newmodel = relate(model, parA = lambda parB: 2*parB)

        will create a new model ``newmodel`` based on ``model`` where the parameter ``parA`` is now
        given by twice the value of parameter ``parB``. The model ``newmodel`` will no longer have ``parA``
        as a model parameter and will have a parameter less than ``model``. The relation is recorded in
        ``newmodel.relations``.
        Multiple parameters can be functionalized by specifying multiple keyword-callable pairs.

    Returns
    -------
    newmodel : :ref:`Model`
        New model object without the functionalized parameters.
    """
    if not isinstance(model,Model):
        raise TypeError('The first argument must be a deerlab.Model object.')
    newmodel = model._derive()

    pending = {dependent: (function,inspect.getfullargspec(function).args) for dependent,function in functions.items()}
    while pending:
        # Relate first the parameters that the other pending functions do not take
        ready = [dependent for dependent in pending if not any(dependent in argnames for _,argnames in pending.values())]
        if len(ready)==0:
            raise RuntimeError('There are cyclic relationships in the parameter definitions that could not be resolved.')
        for dependent in ready:
            function,argnames = pending.pop(dependent)
            _relateparameter(newmodel,dependent,function,argnames)

    # Relate the attached models (e.g. the background model of a dipolar model) in the same
    # way, so that their parameters stay those of the model
    for key,attached in newmodel._attached.items():
        # Relations of the attached model's parameters, and of the parameters they depend on
        attached_functions = {dependent: functions[dependent] for dependent in functions if dependent in attached._params}
        while True:
            needed = {arg for function in attached_functions.values() for arg in inspect.getfullargspec(function).args}
            missing = [dependent for dependent in functions if dependent in needed and dependent not in attached_functions]
            if not missing:
                break
            for dependent in missing:
                attached_functions[dependent] = functions[dependent]
        if attached_functions:
            # The attached model needs all parameters of these relations: add the others,
            # which its function does not depend on
            for name in list(attached_functions) + sorted(needed):
                if name not in attached._params:
                    param = model._params[name]
                    attached.addnonlinear(name,lb=param.lb,ub=param.ub,par0=param.par0,description=param.description,unit=param.unit)
            newmodel._attached[key] = relate(attached,**attached_functions)
    return newmodel
#==============================================================================================

# ---------------------------------------------------------------------
def _relateparameter(model,dependent,function,argnames):
    """
    (Private function)

    Remove a non-linear parameter from a model, in place, and give its value by a function of
    other non-linear parameters.
    """
    if dependent not in model._params:
        raise KeyError(f"The assigned parameter '{dependent}' is not a parameter of the input model.")
    if model._params[dependent].linear:
        raise TypeError(f"Linear parameters cannot be used.")
    for arg in argnames:
        if arg not in model._params:
            raise KeyError(f"The function argument '{arg}' is not a parameter of the input model.")
        if model._params[arg].linear:
            raise TypeError(f"Linear parameters cannot be used.")

    # Position of the dependent parameter among the non-linear parameters (which come first in the vector)
    position = model._positions[dependent].start
    model._relations[dependent] = (function,tuple(argnames),model._params[dependent].originals)
    model._nonlin = [param for param in model._nonlin if param.name!=dependent]
    model._update()

    # Positions of the function arguments among the remaining non-linear parameters
    arguments = np.array([model._positions[name].start for name in argnames],dtype=int)
    model._expand.insert(0,('relate',function,arguments,position))
# ---------------------------------------------------------------------

#---------------------------------------------------------------------
def _weighted(model):
    """
    (Private function)

    Model with the same parameters as the input model, plus a non-linear weight multiplying its response.
    """
    weighted = model._derive()
    # The core evaluates a private copy, so later changes to the input model do not affect it
    weighted._core = _WeightedCore(model._derive())
    weighted._expand = []
    weighted._lingroups,weighted._linreduction = None,None
    weighted._nonlin.append(Parameter(name='weight', lb=0, par0=1, description='Weighting factor'))
    weighted._update()
    return weighted
#---------------------------------------------------------------------

#---------------------------------------------------------------------
def _combinemodels(mode,*inputmodels,addweights=False):
    """
    (Private function)

    Combine multiple ``Model`` objects into a single model. This helper function
    is used by the ``merge`` and ``lincombine`` functions.

    Parameters
    ----------
    mode : str
        The mode of combination: ``'merge'`` (one response per model) or ``'lincombine'``
        (the sum of the model responses).

    inputmodels : ``Model`` objects
        Any number of models to be combined.

    addweights : bool, optional
        If ``True``, add weighting factors to the combined model. These weighting
        factors can be used to adjust the contribution of each individual
        model to the combined model. The default is ``False``.

    Returns
    -------
    combmodel : Model object
        The combined model.
    """
    if len(inputmodels)==1:
        return inputmodels[0]

    models = []
    for inputmodel in inputmodels:
        # Copies with their own parameters, to avoid modifying the input models
        model = _weighted(inputmodel) if addweights else inputmodel._derive()
        # If one of the models has linear parameters, but not the others
        # add a dummy unity linear parameter
        if model.Nlin==0:
            model.addlinear('scale',par0=1,lb=0, description='Scaling factor')
        models.append(model)

    # The parameters and constants of the N-th model take the suffix _N
    def suffixed(group):
        return [param._renamed(f'{param.name}_{n+1}',f'_{n+1}') for n,model in enumerate(models) for param in getattr(model,group)]
    constants = [f'{argname}_{n+1}' for n,model in enumerate(models) for argname,_ in model._constants]
    # The constants come first in the signature, and the parameters are set below
    combinedModel = Model(_no_function,constants=constants,signature=constants)
    combinedModel._core = _CombinedCore(models,mode)
    combinedModel._nonlin = suffixed('_nonlin')
    combinedModel._lin = suffixed('_lin')
    # The relations of the models carry over, with the suffix of their model
    for n,model in enumerate(models):
        suffix = lambda names: tuple(f'{name}_{n+1}' for name in names)
        for name,(function,argnames,originals) in model._relations.items():
            combinedModel._relations[f'{name}_{n+1}'] = (function,suffix(argnames),suffix(originals))
    combinedModel._update()

    # Add parent models: copies, so that changing them does not change the submodels the core evaluates
    combinedModel.parents = [model._derive() for model in models]
    return combinedModel
#---------------------------------------------------------------------

#==============================================================================================
def merge(*inputmodels,addweights=False):
    """
    Create a multi-response model from multiple individual models.

    Parameters
    ----------
    inputmodels : :ref:`Model` objects
        Model objects to be combined. If one of the models has no linear parameters, a linear
        scaling factor parameters will be added. The names of the ``N``-th input model parameter will be
        changed by a suffix ``_N`` in the new model. Example::

            newmodel = merge(model1,model2)
            newmodel.parA_1 # Originally parA from model1
            newmodel.parA_2 # Originally parA from model2


    addweights : boolean, optional
        If true, the function will add a non-linear weight parameter for each model response
        even if the individual models have linear parameters.

    Returns
    -------
    newmodel : :ref:`Model`
        New model object taking the combined parameter set and returning a list of model reponses
        correponding to each of the input models.
    """
    return _combinemodels('merge',*inputmodels,addweights=addweights)
#==============================================================================================

#==============================================================================================
def lincombine(*inputmodels,addweights=False):
    """
    Create model whose response is a linear combination of multiple individual model responses.

    Parameters
    ----------
    inputmodels : :ref:`Model` objects
        Model objects whose linear responses are to be linearly combined. If one of the models
        has no linear parameters, a linear scaling factor parameters will be added. The names
        of the ``N``-th input model parameter will be changed by a suffix ``_N`` in the new model. Example::

            newmodel = lincombine(model1,model2)
            newmodel.parA_1 # Originally parA from model1
            newmodel.parA_2 # Originally parA from model2

    addweights : boolean, optional
        If true, the function will add a non-linear weight parameter for each model response
        even if the individual models have linear parameters.

    Returns
    -------
    newmodel : :ref:`Model`
        New model object taking the combined parameter set and returning a response that is a linear
        combination of the input models.
    """
    return _combinemodels('lincombine',*inputmodels,addweights=addweights)
#==============================================================================================

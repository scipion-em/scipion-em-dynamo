# -*- coding: utf-8 -*-
# **************************************************************************
# *
# * Authors:     Estrella Fernandez Gimenez (me.fernandez@cnb.csic.es)
# *              Scipion Team (scipion@cnb.csic.es)
# *
# *  BCU, Centro Nacional de Biotecnologia, CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
import os
from enum import Enum
from os.path import join, abspath
import numpy as np
from dynamo.protocols.protocol_base_dynamo import DynamoProtocolBase
from pwem.emlib.image.image_readers import EmImageReader
from pwem.objects.data import SetOfVolumes, FSC, SetOfFSCs
from pyworkflow.object import Set, String
from pyworkflow.protocol import GPU_LIST, USE_GPU
from pyworkflow.protocol.params import PointerParam, BooleanParam, IntParam, StringParam, LEVEL_ADVANCED, \
    NumericListParam, Form
from pyworkflow.utils import Message
from pyworkflow.utils.path import makePath
from dynamo import Plugin
from dynamo.convert import writeSetOfVolumes, writeDynTable, dynTableLine2Subtomo
from tomo.protocols.protocol_base import ProtTomoSubtomogramAveraging
from tomo.objects import AverageSubTomogram, SetOfSubTomograms

IMPORT_CMD_FILE = 'prepareProject.m'
SHOW_PROJECT_CMD_FILE = "showProject.m"
ALIGNMENT_CMD_FILE = "runAlign.m"
DEFAULT_DIM = "0"
DYNAMO_ALIGNMENT_PROJECT = 'dynamoAlignmentProject'
INI_TABLE = "initialTable.tbl"
DATADIR_NAME = "data"
MASKSDIR_NAME = "masks"
TEMPLATESDIR_NAME = 'templates'

# Cone flip modes
NO_INVERSION = 0
INVERTED_COARSEST = 1
INVERTED_ALL_REF_LEVELS = 2
FLIP_MODES = [NO_INVERSION, INVERTED_COARSEST, INVERTED_ALL_REF_LEVELS]

# Particles for averaging thresholding modes
NO_THRESHOLD = 0
ABS_THRESHOLD = 1
EFF_THRESHOLD_1 = 2
EFF_THRESHOLD_2 = 3
TOTAL_NO_PARTICLES_BY_CC = 4
FRACTION_NO_PARTICLES = 5
AVG_THRESHOLD_MODES = [NO_THRESHOLD, ABS_THRESHOLD, EFF_THRESHOLD_1, EFF_THRESHOLD_2, TOTAL_NO_PARTICLES_BY_CC,
                       FRACTION_NO_PARTICLES]

# Area search modes
NO_LIMITS = 0
CENTER_OF_THE_BOX = 1
FROM_PREVIOUS_ESTIMATION = 2
FROM_FIRST_ITER_ROUND = 3
FROM_FIRST_ITER_PRJ = 4
AREA_SEARCH_MODES = [NO_LIMITS, CENTER_OF_THE_BOX, FROM_PREVIOUS_ESTIMATION, FROM_FIRST_ITER_ROUND, FROM_FIRST_ITER_PRJ]


class DynRefineOuts(Enum):
    subtomograms = SetOfSubTomograms
    average = AverageSubTomogram
    fscs = SetOfFSCs


class DynamoSubTomoMRA(DynamoProtocolBase, ProtTomoSubtomogramAveraging):
    """
    This protocol performs subtomogram alignment and averaging using the
    Dynamo framework for cryo-electron tomography data analysis. Its
    purpose is to iteratively align subtomograms into a common reference
    frame in order to improve structural signal, generate refined average
    densities, and evaluate the consistency of the reconstruction through
    resolution estimation and correlation analysis.

    AI Generated:

    Dynamo Subtomogram Alignment (DynamoSubTomoMRA) - User Manual
        Overview

        The Dynamo Subtomogram Alignment protocol is designed to align and
        average subtomograms extracted from cryo-electron tomography data.
        In biological workflows, subtomogram averaging is used to improve
        the signal-to-noise ratio of repeated molecular structures embedded
        within tomograms, enabling the visualization of macromolecular
        assemblies in their native cellular context.

        The protocol iteratively refines the orientation and position of
        each subtomogram relative to a reference template. Through repeated
        rounds of alignment and averaging, structurally conserved features
        become enhanced while noise and random variations are progressively
        suppressed. This process is particularly important for studying
        membrane complexes, cytoskeletal assemblies, ribosomes, viral
        particles, and other macromolecular systems observed in situ.

        Inputs and General Workflow

        The protocol requires a set of subtomograms and a reference
        template volume. The subtomograms represent individual particles
        extracted from tomographic reconstructions, while the template
        defines the initial structural model used for alignment. In most
        biological workflows, the template may come from a previous average,
        an external reconstruction, or an experimentally derived low
        resolution map.

        The workflow begins by preparing the particle dataset and importing
        it into a Dynamo alignment project. The protocol then performs
        iterative alignment rounds in which each subtomogram is rotationally
        and translationally searched against the reference. After each
        iteration, aligned particles contribute to a new average density
        that becomes the reference for the next refinement cycle.

        Multiple refinement rounds can be configured with different particle
        dimensions and angular search parameters. This strategy is commonly
        used to begin with coarse searches at reduced particle size and
        progressively transition toward finer refinements at higher
        resolution. Such multiscale refinement approaches are widely used in
        cryo-ET workflows because they improve stability and computational
        efficiency.

        Angular Search and Orientation Refinement

        A major component of the protocol is the angular search strategy.
        The alignment process explores possible orientations of the
        subtomograms relative to the template through cone-based and
        azimuthal rotational searches. These searches determine how broadly
        the protocol explores orientation space during refinement.

        Wide angular ranges are useful when the initial orientations are
        uncertain, such as during early exploratory refinements or when
        particles originate from heterogeneous tomographic environments.
        Narrow angular ranges are more appropriate when particles are
        already approximately aligned and only local refinement is required.

        The protocol also supports refinement iterations that progressively
        reduce the angular sampling interval. This allows the alignment to
        converge toward increasingly precise orientations while maintaining
        computational feasibility.

        For elongated or directionally ambiguous particles, optional angular
        flip modes can be enabled. These options are biologically useful for
        assemblies where head-tail orientation may not be reliably known,
        such as filament decorations or asymmetric tubular structures.

        Shift Restrictions and Spatial Constraints

        Translational refinement is controlled through configurable shift
        limits. These parameters determine how far subtomograms are allowed
        to move during alignment relative to their previous positions.

        Restricting translational searches is biologically important because
        unconstrained alignment may cause particles to drift toward noise or
        neighboring densities. Conservative shift limits are generally
        recommended when particle coordinates are already reliable, while
        broader searches may be needed during exploratory stages.

        The protocol also supports particle separation constraints within
        tomograms. This feature prevents overlapping or duplicated particles
        from simultaneously contributing to the final average. In crowded
        cellular environments, this can significantly improve the biological
        consistency of the reconstruction.

        Masking and Focused Alignment

        Several mask types can be applied during refinement to focus the
        alignment on biologically relevant regions of the structure. The
        alignment mask is particularly important because it determines which
        regions contribute to local correlation calculations during the
        orientation search.

        In practical biological applications, masking is often essential for
        flexible or multi-domain assemblies. By focusing the alignment on a
        stable structural core, the protocol can avoid instability caused by
        highly mobile regions or surrounding solvent noise.

        Additional Fourier and smoothing masks can also be provided for
        specialized workflows involving adaptive filtering or resolution
        estimation. These options are especially relevant in advanced
        subtomogram averaging strategies aimed at maximizing structural
        interpretability.

        Thresholding and Particle Selection

        The protocol includes several thresholding strategies that determine
        which particles contribute to the average after each iteration.
        These strategies are based on cross-correlation values between the
        particles and the reference.

        In biological datasets, some particles may represent damaged
        complexes, contaminants, incorrect picks, or structurally divergent
        conformations. Thresholding helps reduce the influence of these
        problematic particles by selecting only the most consistent
        alignments for averaging.

        Different thresholding modes allow selection based on absolute
        correlation values, statistical criteria, or fractions of the best
        particles. Conservative thresholding often improves map quality but
        may reduce the number of contributing particles, whereas permissive
        thresholds preserve particle count at the expense of structural
        homogeneity.

        Filtering and Symmetry

        The protocol supports high-pass and low-pass Fourier filtering
        during refinement. These filters help suppress noise and limit the
        frequency range used for alignment. In most biological applications,
        low-resolution information dominates early refinement stages, while
        higher frequencies become increasingly important as alignment
        converges.

        Symmetry operators can also be applied to the reference during
        averaging. Rotational, helical, and polyhedral symmetries are
        supported. Symmetry can substantially improve the quality of the
        final reconstruction when biologically justified, but incorrect
        symmetry assignment may introduce severe structural artifacts.

        Biological users should therefore apply symmetry only when strong
        experimental evidence supports its presence in the target assembly.

        GPU Acceleration and Computational Resources

        The protocol supports both CPU and GPU execution modes. GPU
        acceleration is particularly advantageous for large subtomogram
        datasets because angular searches and cross-correlation operations
        are computationally intensive.

        In practice, large-scale subtomogram averaging projects involving
        thousands of particles benefit substantially from GPU execution.
        However, memory limitations should be considered carefully,
        especially when using large particle boxes or high-resolution
        searches.

        Outputs and Biological Interpretation

        The protocol produces aligned subtomograms, refined average volumes,
        and Fourier Shell Correlation curves that estimate the resolution of
        the reconstruction. The aligned subtomograms preserve their original
        identities while incorporating updated orientation and shift
        parameters derived from the refinement.

        The final average volume represents the consensus structure obtained
        from the selected particle population. Biologically, this average
        highlights conserved structural features and suppresses random noise.
        However, users should remember that averaging heterogeneous
        conformations may obscure biologically meaningful variability.

        The FSC curves provide an estimate of reconstruction consistency and
        effective resolution. These measurements are commonly used to assess
        map quality and refinement convergence in cryo-ET workflows.

        Practical Recommendations

        For most biological studies, it is advisable to begin with moderate
        angular sampling and conservative shift limits. Early refinement
        rounds should prioritize robustness over precision, while later
        rounds can progressively tighten angular and translational searches.

        Proper masking is often the single most important factor for
        achieving stable refinements, especially in flexible or partially
        occupied complexes. Users should carefully design masks that include
        structurally conserved regions while excluding noisy surroundings.

        Thresholding strategies should also be tuned cautiously. Aggressive
        particle exclusion may artificially improve apparent resolution
        while discarding biologically relevant variability. Conversely,
        overly permissive thresholds may blur the final reconstruction.

        Final Perspective

        Subtomogram averaging is fundamentally a biological interpretation
        process rather than only a computational optimization task. The
        quality of the final reconstruction depends strongly on thoughtful
        parameter selection, biologically meaningful masking, careful
        control of heterogeneity, and realistic interpretation of the
        resulting averages.

        When applied carefully, the protocol enables the structural analysis
        of macromolecular assemblies directly within their native cellular
        environment, providing insights that are often inaccessible through
        conventional single-particle approaches.
    """
    _label = 'Subtomogram alignment'
    _possibleOutputs = DynRefineOuts

    def __init__(self, **args):
        ProtTomoSubtomogramAveraging.__init__(self, **args)
        self.dynTableDict = None
        self.dimRounds = String()
        self.masksDir = None
        self.doMra = None

    @classmethod
    def getUrl(cls):
        return "https://wiki.dynamo.biozentrum.unibas.ch/w/index.php/Alignment_project"

    # --------------------------- DEFINE param functions ------------------------

    def _defineParams(self, form: Form):
        form.addSection(label=Message.LABEL_INPUT)
        form.addHidden(USE_GPU, BooleanParam,
                       default=True,
                       label="Use GPU for execution",
                       help="This protocol has both CPU and GPU implementation. Select the one you want to use.")
        form.addHidden(GPU_LIST, StringParam, default='0',
                       expertLevel=LEVEL_ADVANCED,
                       label="Choose GPU IDs",
                       help="Add a list of GPU devices that can be used")
        form.addParam('inputVolumes', PointerParam,
                      pointerClass="SetOfSubTomograms",
                      strict=True,
                      important=True,
                      label='Set of subtomograms',
                      help="Set of subtomograms to align with dynamo")
        form.addParam('templateRef', PointerParam,
                      pointerClass='Volume',
                      important=True,
                      label="Template",
                      help='The size of the template should be equal or smaller than the size of the particles.')  # If you '
        # 'pass a single file in multi-reference modus (MRA), Dynamo will just made copies of it.')
        form.addParam('numberOfIters', NumericListParam,
                      label='Iterations (R)',
                      important=True,
                      default=5,
                      help="Number of iterations per round (R). Used to identify the number of rounds desired to be "
                           "carried out.")
        form.addParam('dim', NumericListParam,
                      label='Particle dimensions (R)',
                      default=DEFAULT_DIM,
                      help="If only one round, leave 0 to use the size of your particle. If working with multiple "
                           "rounds, the size of the particles for each round is expected to be explicitly specified. "
                           "If not, the size of the input particles will be used for all the rounds. This option can "
                           "be used, for example, to reduce the particles size for a particular round and increase the "
                           "speed. E.g.: 64 128 128.")
        form.addBooleanParam('useDynamoGui', 'Launch dynamo GUI',
                             default=False,
                             expertLevel=LEVEL_ADVANCED,
                             help="Launches Dynamo's alignment project GUI. Do not 'Run' the project,"
                                  " Scipion will do it for you.")

        form.addSection(label='Masks')
        form.addParam('alignMask', PointerParam,
                      pointerClass='Volume',  # SetOfVolumes',
                      label="Alignment mask (opt)",
                      allowsNull=True,
                      help='This is the MOST important mask from the different types that can be used by Dynamo. '
                           'It is used for the local correlation. The template is rotated and shifted (virtually, '
                           'through fourier acceleration). At each posible combination of rotation angles and shift, '
                           'the mask is also rotated and shifted, defining a moving region inside the template. '
                           'The rotated and shifted template is compared to the data particle only inside this moving '
                           'region. See more details in '
                           'https://wiki.dynamo.biozentrum.unibas.ch/w/index.php/Alignment_mask.')
        # TODO: only for MRA --> uncomment when it's offered again
        # form.addParam('cmask', PointerParam,
        #               pointerClass='Volume, SetOfVolumes',
        #               label="Classification mask (opt)",
        #               allowsNull=True,
        #               condition='Only for multirreference')
        form.addParam('fmask', PointerParam,
                      pointerClass='Volume',  # SetOfVolumes',
                      label="Fourier mask on template (opt)",
                      allowsNull=True,
                      help='Used in very few special cases. The Fourier Mask that you define on a template during an '
                           'alignment project describes the Fourier content of the template, not the one of the data '
                           'particles. It does not reflect directly the missing wedge of the tomogram. See more '
                           'details in '
                           'https://wiki.dynamo.biozentrum.unibas.ch/w/index.php/Fourier_mask_on_template.')
        form.addParam('smask', PointerParam,
                      pointerClass='Volume',  # SetOfVolumes',
                      label="Fourier Shell Correlation mask (opt)",
                      allowsNull=True,
                      help='Used in the context of adaptive bandpass filtering. This procedure needs an automatic '
                           'evaluation of the attained resolution at each iteration step. This is performed through '
                           'and FSC computation of the averages computed independently in the different channels of '
                           'the odd/even computation. See more details in '
                           'https://wiki.dynamo.biozentrum.unibas.ch/w/index.php/Smoothing_mask')

        form.addSection(label='Angular scanning')
        form.addParam('cr', NumericListParam,
                      label='Cone aperture (R)',
                      default=360,
                      help="The ‘cone_’ parameters define a set of orientations that will be sampled around a "
                           "previously determined old orientation. Here we speak of orientations of the vertical axis "
                           "of the template, not full unconstrained rotations. Allowing this axis to move inside a "
                           "cone involves only two Euler angles (tdrot and tilt).\n\n"
                           "‘cone_range’, is the extent of this cone in degrees (360 being the full possible range of "
                           "axis orientations).")
        form.addParam('cs', NumericListParam,
                      label='Cone sampling (R)',
                      default=45,
                      help="The ‘cone_’ parameters define a set of orientations that will be sampled around a "
                           "previously determined old orientation. Here we speak of orientations of the vertical axis "
                           "of the template, not full unconstrained rotations. Allowing this axis to move inside a "
                           "cone involves only two Euler angles (tdrot and tilt).\n\n"
                           "’cone_sampling’ is the step inside the cone defined by ´cone_range´, also in degrees. "
                           "The orientations are generated so as to provide an uniform coverage.")
        form.addParam('cf', NumericListParam,
                      label='Cone flip (R)',
                      default=0,
                      expertLevel=LEVEL_ADVANCED,
                      help='Generates a mirrored scanning geometry: the "cone" of directions is complemented with the '
                           'diametrally oposed cone.\n'
                           'This is useful when averaging elongated particles in the case in which the direction of '
                           'each one is not certain, i.e., the initial table catches the overall orientation of each '
                           'particle, but it is not certain on which end is the "head" and which is the "tail", so '
                           'that the refinement should allow "flippling" the particles (but still produce a scanning '
                           'set of angles concentrated along the axis of the particle). Values:\n'
                           '\n\t* 0:  No inversion of the cone (default!)'
                           '\n\t* 1:  The cone is inverted only for the coarsest level of the multigrid refinement'
                           '\n\t* 2:  The cone is inverted for all refinement levels')
        form.addParam('inplane_range', NumericListParam,
                      label='Azimuth rotation range (R)',
                      default=360,
                      help='The ‘inplane_’ parameters complete the set of scanned Euler triplets. After each of the '
                           'axis reorentations defined by the ‘cone_’ parameters, the template will be rotated about '
                           'the new orientation of its axis. This involves only the ‘narot’ angle.\n\n'
                           '‘inplane_range’ defines the angular interval to be scanned around the old value of narot.')
        form.addParam('inplane_sampling',
                      NumericListParam,
                      label='Azimuth rotation sampling (R)',
                      default=45,
                      help='The ‘inplane_’ parameters complete the set of scanned Euler triplets. After each of the '
                           'axis reorentations defined by the ‘cone_’ parameters, the template will be rotated about '
                           'the new orientation of its axis. This involves only the ‘narot’ angle.\n\n'
                           'The project parameter ‘inplane_range’ defines the angular interval to be scanned around '
                           'the old value of narot, and ‘inplane_sampling’ defines the interval.')
        form.addParam('inplane_flip', NumericListParam,
                      label='Azimuth flip (R)',
                      default=0,
                      expertLevel=LEVEL_ADVANCED,
                      help='Flips the set of inplane rotations.\n'
                           'The set of inplane rotations to scan will be the original set plus the flipped '
                           'orientations.\n'
                           'This is useful when the particles have a directionality, but it is not very well defined. '
                           'For instance, if you have decorations on a microtubule, you might expect that most of them '
                           'will have similar orientations along the direction of the tube. However, this direction '
                           'might not be obvious: if you have particles coming from two different tubes, reducing the '
                           'span of azimuthal rotations to a narrow set along the estimated direction of the tube '
                           'might be dangerous, as the particles from the two tubes might be oriented in different '
                           'directions.Values:\n'
                           '\n\t* 0  :  no flip (default).'
                           '\n\t* 1  :  flips the coarsest level  in the multilevel grid.'
                           '\n\t* 2  :  flips the full set (all levels).')
        form.addParam('rf', NumericListParam,
                      default=5,
                      label='Refine iterations per particle (R)',
                      help="How many refinement iterations are carried out on each single particle. This refinement "
                           "when comparing rotations of the reference against the data, takes the best orientation and "
                           "looks again with a finer sampling. The sampling in the refined search will be half of the "
                           "sampling used in the original one.  The range of the refined search encompasses all the "
                           "orientations that neighobur the best orientation found in the original search.")
        form.addParam('rff', NumericListParam,
                      label='Refine factor (R)',
                      default=2,
                      help="Controls the size of the angular neighborhood during the local refinement of the angular "
                           "grid.")

        form.addSection('Shift limits')
        form.addParam('lim', NumericListParam,
                      label='Shift limits (R)',
                      default='4',
                      help='Restricts the search area to an sphere of the given radius centered and oriented in the '
                           'last found position (Ellipsoid will be implemented soon).')
        # TODO: manage this properly or directly offer only the sphere
        # 'Restricts the search area to an ellipsoid centered and oriented in the last found '
        #      'position. The three parameters are the semi-axes of the ellipsoid.')
        form.addParam('limm', NumericListParam,
                      default=NO_LIMITS,
                      label='Shift limiting way (R)',
                      help='States how exactly the shifts (area search) will be interpreted:\n'
                           '\n\t* 0:  no limitations (can easily produce artifacts if the initial reference is bad).'
                           '\n\t* 1:  limits are understood from the center of the particle cube.'
                           '\n\t* 2:  limits are understood from the previous estimation on the particle position '
                           '(i.e., the shifts available) With this option, the origin of the shifts changes at every '
                           'iteration.'
                           '\n\t* 3:  limis are understood from the estimation provided for the first iteration of the '
                           'round. The origin of the shifts will change at each round.'
                           '\n\t* 4:  limis are understood from the estimation provided for the first iteration of the '
                           'project. The origin of the shifts is thus defined for the full project, and stays static '
                           'all during the full computation.\n\n'
                           'Note that options 3 and 4 are useful to avoid particles gradually shifting away from '
                           'the initially user-entered locations.')
        form.addParam('separation', IntParam,
                      label='Separation in tomogram [pix.] (R)',
                      default=0,
                      help='When tuned to  positive number, it will check the relative positions (positions in the '
                           'tomogram+shifts) of all the particles in each tomogram separately. Whenever two particles '
                           'are closer together than "separation_in_tomogram", only the particle with the higher '
                           'correlation will stay.')

        form.addSection(label='Thresholding')
        form.addParam('threshold', NumericListParam,
                      label='Threshold parameter (R)',
                      default=0.2,
                      help='Different thresholding policies can be used in order to select which particles are averaged'
                           ' in view of their CC (cross correlation value) . The value of the thresholding parameter '
                           'defined here  will be interpreted differently depending on the "threshold_modus"')
        form.addParam('thresholdMode', NumericListParam,
                      default=NO_THRESHOLD,
                      label='Threshold modus (R)',
                      help='Specify which particles contribute to the average at the end of each iteration. '
                           'Different thresholding policies can be used to select particles according to their CC '
                           'value. Thus value of the "threshold" parameter you input  (denoted as THRESHOLD below) '
                           'will be interpreted differently depending on the "threshold_modus" defined here.\n\n'
                           'Possible values of the thresholding policy "threshold_modus":\n'
                           '\n\t* 0: no thresholding policy'
                           '\n\t* 1: THRESHOLD is an absolute threshold (only particles with CC above this value are '
                           'selected).'
                           '\n\t* 2: effective threshold = mean(CC) * THRESHOLD.'
                           '\n\t* 3: effective threshold = mean(CC) + std(CC) * THRESHOLD.'
                           '\n\t* 4: THRESHOLD is the total number of particles (ordered by CC ).'
                           '\n\t* 5: THRESHOLD ranges between 0 and 1  and sets the fraction of particles.')
        # '\n\t* 11,21,31,34,41,51: select the same particles as 1,2,3,4 or 5, BUT non selected '
        # 'particles will be excluded:'
        # '\n\t\t- from averaging in the present iteration, and'
        # '\n\t\t- ALSO from alignment in the next iteration (unlike 1,2,3,4,5).')
        form.addParam('threshold2', NumericListParam,
                      label='Second threshold parameter (R)',
                      default=0.2,
                      expertLevel=LEVEL_ADVANCED,
                      help="Thresholding II is operated against the average produced by the particles that survived"
                           "the first thresholding.")
        form.addParam('thresholdMode2', NumericListParam,
                      default=NO_THRESHOLD,
                      label='Second threshold modus (R)',
                      expertLevel=LEVEL_ADVANCED,
                      help="Thresholding II is operated against the average produced by the particles that survived "
                           "the first thresholding. It uses the same syntax as Threshold I")

        form.addSection(label='Cross correlation')
        form.addParam('high', NumericListParam,
                      label='High pass (R)',
                      default=2,
                      help='Cut off frequency for high pass filtering. The units are pixels in the Fourier space of '
                           'the particle (if your template is smaller than the data, the bandpass parameters will be '
                           'rescaled). The bandpass works with a soft mask, allowing a smoothing window of two pixels '
                           'around the cut frequency.')
        form.addParam('low', NumericListParam,
                      label='Low frequency (R)',
                      default=32,
                      help='Cut off frequency for low pass filtering. The units are pixels in the Fourier space of the '
                           'particle (if your template is smaller than the data, the bandpass parameters will be '
                           'rescaled). The bandpass works with a soft mask, allowing a smothing window of two pixels '
                           'around the cut frequency.')
        form.addParam('sym', StringParam,
                      default='c1',
                      label='Symmetry group (R)',
                      help="Symmetrization is applied at the beginning of the round to the input reference. It is also "
                           "used during the computation of the [eo_fsc] or the iteration.\n"
                           "First chars in string indicate thetype of symmetry operator:\n"
                           "\n\t* 'c'  rotational symmetry around z."
                           "\n\t* 'h'  helical symmetry around z  (parameters: dpsi; dz)."
                           "\n\t* 'ico'  icosahedral symmetry."
                           "\n\t* 'cbo' for cuboctahedral symmetry.\n"
                           "The rest of the string contains the respective parameters. Examples: 'c1', 'h60,5' ,"
                           "'h[60,5]','h[-60,5]'")
        form.addParam('ccmatrixBatch', IntParam,
                      label='Cross-correlation matrix batch',
                      default=128,
                      expertLevel=LEVEL_ADVANCED,
                      help="Number of particles to be kept in memory simultaneously during the computation of the "
                           "ccmatrix. The larger this number, the more efficient the algorithm performance, as more "
                           "computations can be kept for reuse.However, trying to keep all the particles in memory can "
                           "lead to saturate it,blocking the CPU. Additionally, a small batch allows to divide the "
                           "matrix in more blocks. This might be useful in parallel computations.")
        self.insertBinThreads(form)

        # form.addParam('pca', BooleanParam,
        #               label='Perform PCA',
        #               default=False,
        #               help="If selected, principal component analysis (PCA) is carried out.")
        # form.addSection(label='Initial density')
        # form.addParam('compensateMissingWedge', BooleanParam,
        #               label='Compensate for missing wedge',
        #               default=False,
        #               condition="refMode == %i" % MODE_GEN_REF,
        #               help="If 'Yes' is selected, this operation will be performed using the method "
        #                    "dynamo_table_randomize_azimuth.")
        # form.addParam('ccmatrix', BooleanParam,
        #               label='Compute  cross-correlation matrix',
        #               default=False,
        #               help="Computation of a Cross-Correlation matrix among the aligned particles.")
        # form.addParam('ccmatrixType', StringParam,
        #               label='Cross-correlation matrix type',
        #               default='align',
        #               condition="ccmatrix",
        #               expertLevel=LEVEL_ADVANCED,
        #               help="string with three characters, each position controling a different aspect: thresholding, "
        #                    "symmetrization, compensation")

    # --------------------------- INSERT steps functions --------------------------------------------
    def _insertAllSteps(self):
        self.initialize()
        self._insertFunctionStep(self.convertInputStep, needsGPU=False)
        self._insertFunctionStep(self.alignStep, needsGPU=True)
        self._insertFunctionStep(self.createOutputStep, needsGPU=False)
        # if self.doMra:
        #     self._insertFunctionStep(self.closeSetsStep)

    # --------------------------- STEPS functions -------------------------------
    def initialize(self):
        # self.doMra = isinstance(self.templateRef.get(), SetOfVolumes)
        nRounds = len(self.numberOfIters.getListFromValues())
        self.dimRounds.set(self.getDimRounds(nRounds))

    def convertInputStep(self):
        dataDir = self._getExtraPath(DATADIR_NAME)
        self.masksDir = self._getExtraPath(MASKSDIR_NAME)
        makePath(*[dataDir, self.masksDir])
        inputVols = self.inputVolumes.get()
        # Convert the input particles into .em if necessary
        areInEmFormat = inputVols.getFirstItem().getFileName().endswith('.em')
        dataDirName = join(dataDir, "particle_")
        writeSetOfVolumes(inputVols, dataDirName, 'id')

        # Write the tbl file with the data read from the introduced particles
        fnTable = self._getExtraPath(INI_TABLE)
        with open(fnTable, 'w') as fhTable:
            writeDynTable(fhTable, inputVols)

        # NOTE for rounds: There are up to 8 rounds. round's params can be specified like:
        # dvput('dynamoAlignmentProject', 'cr_r2', '360');  --> note "_r2" for round 2
        with open(self._getExtraPath(IMPORT_CMD_FILE), 'w') as fhCommands:
            content = "dcp.new('%s', 'data', '%s', 'gui', 0)\n" % (DYNAMO_ALIGNMENT_PROJECT, DATADIR_NAME)
            if not areInEmFormat:
                content += "dynamo_data_format('%s/particle_*.mrc', 'data', 'modus', 'convert', 'extension', '.em')\n" \
                           % DATADIR_NAME
            template = self.templateRef.get()
            if self.doMra:
                templatesDir = self._getExtraPath(TEMPLATESDIR_NAME)
                makePath(templatesDir)
                # Reference management
                refFileNames = [abspath(ref.getFileName()) for ref in self.templateRef.get()]
                content += "dynamo_write_multireference(%s, 'template', '%s')\n" % \
                           (str(refFileNames).replace('[', '{').replace(']', '}'), TEMPLATESDIR_NAME)
                content += self.get_dvput('table', INI_TABLE)
            else:
                content += self.get_dvput('table', INI_TABLE)
                if template:
                    # The template will be a volume (validation method ensures it)
                    referenceName = 'template.em'
                    templateOrigFName = template.getFileName()
                    if not templateOrigFName.endswith('.em'):
                        content += "object = dynamo_read('%s')\n" % abspath(templateOrigFName)
                        content += "dynamo_write(object, '%s')\n" % abspath(self._getExtraPath(referenceName))
                    # convertOrLinkVolume(template, self._getExtraPath(referenceName))
                    content += self.get_dvput('template', referenceName)

            # Masks management
            masks = [self.alignMask.get(), self.fmask.get(), self.smask.get()]  # self.cmask.get()
            for mask in masks:
                content += self.prepareMask(mask)

            # Write the file that will be passed to Dynamo
            fhCommands.write(content)

        Plugin.runDynamo(self, IMPORT_CMD_FILE, cwd=self._getExtraPath())

    def alignStep(self):
        with open(self._getExtraPath(ALIGNMENT_CMD_FILE), 'w') as fhCommands2:
            alignmentCommands = self.get_computing_command()
            if not self.useDynamoGui:
                # alignmentCommands += "dynamo_vpr_run('%s','check',true,'unfold',true)" % DYNAMO_ALIGNMENT_PROJECT
                alignmentCommands += "dvcheck('%s')\n" % DYNAMO_ALIGNMENT_PROJECT
                alignmentCommands += "dvunfold('%s')\n" % DYNAMO_ALIGNMENT_PROJECT
            fhCommands2.write(alignmentCommands)

        Plugin.runDynamo(self, ALIGNMENT_CMD_FILE, cwd=self._getExtraPath())
        if self.useDynamoGui:
            self.showDynamoGUI()

        # This way shows output more or less on the fly.
        self.runJob("./%s.exe" % DYNAMO_ALIGNMENT_PROJECT, [], env=Plugin.getEnviron(gpuId=self.getGpuList()[0]),
                    cwd=self._getExtraPath())

        resultsDir = self.getLastIterResultsDir()
        if not os.path.exists(resultsDir):
            raise RuntimeError("No results folder (%s) was generated. "
                               "Probably there has been an error while running the alignment in Dynamo. "
                               "Please, see run.stdout log for more details." % resultsDir)

    def createOutputStep(self):
        niters = self.getTotalIterations()
        inputSetPointer = self.inputVolumes
        inputSet = inputSetPointer.get()

        if self.doMra:
            fhSurvivRefs = open(self._getExtraPath('%s/results/ite_%04d/currently_surviving_references_ite_%04d.txt')
                                % (DYNAMO_ALIGNMENT_PROJECT, niters, niters), 'r')
            nline = next(fhSurvivRefs).rstrip()
            for nref in range(len(nline.split())):
                ref = int(nline.split()[nref])
                subtomoSet = self._createSetOfSubTomograms()
                inputSet = self.inputVolumes.get()
                subtomoSet.copyInfo(inputSet)
                self.fhTable = open(
                    self._getExtraPath('%s/results/ite_%04d/averages/refined_table_ref_%03d_ite_%04d.tbl') %
                    (DYNAMO_ALIGNMENT_PROJECT, niters, ref, niters), 'r')
                subtomoSet.copyItems(inputSet, updateItemCallback=self._updateItem)
                self.fhTable.close()
                averageSubTomogram = AverageSubTomogram()
                averageSubTomogram.setFileName(
                    self._getExtraPath('%s/results/ite_%04d/averages/average_ref_%03d_ite_%04d.em')
                    % (DYNAMO_ALIGNMENT_PROJECT, niters, ref, niters))
                averageSubTomogram.setSamplingRate(inputSet.getSamplingRate())

                name = 'outputSubtomogramsRef%s' % str(ref)
                args = {name: subtomoSet}
                subtomoSet.setStreamState(Set.STREAM_OPEN)
                self._defineOutputs(**args)
                self._defineSourceRelation(inputSet, subtomoSet)

                name2 = 'AverageRef%s' % str(ref)
                args2 = {name2: averageSubTomogram}
                self._defineOutputs(**args2)
                self._defineSourceRelation(inputSetPointer, averageSubTomogram)
        else:
            averageSubTomogram = AverageSubTomogram()
            outSubtomos = SetOfSubTomograms.create(self._getPath(), template='subtomograms%s.sqlite')
            outSubtomos.copyInfo(inputSet)
            outSubtomos.copyItems(inputSet, updateItemCallback=self._updateItem)
            # Fill the resulting average object
            sRate = inputSet.getSamplingRate()
            avgEmFile = join(self.getLastIterAvgsDir(), 'average_symmetrized_ref_001_ite_%04d.em' % niters)
            avgMrcFile = avgEmFile.replace('.em', '.mrc')
            emFileHeaders = EmImageReader()
            emFileHeaders.emToMrc(avgEmFile, avgMrcFile)
            averageSubTomogram.setFileName(avgMrcFile)
            averageSubTomogram.setSamplingRate(sRate)
            averageSubTomogram.fixMRCVolume(setSamplingRate=sRate)  # Update sampling rate in file header
            # Generate the FSC curve
            fscs = self.genFSCs(niters, sRate)
            # Define outputs and relations
            outsDict = {self._possibleOutputs.subtomograms.name: outSubtomos,
                        self._possibleOutputs.average.name: averageSubTomogram,
                        self._possibleOutputs.fscs.name: fscs}
            self._defineOutputs(**outsDict)
            self._defineSourceRelation(inputSetPointer, outSubtomos)
            self._defineSourceRelation(inputSetPointer, averageSubTomogram)
            self._defineSourceRelation(inputSetPointer, fscs)

    def genFSCs(self, nIters, sRate):
        # dimVals = self.dim.getListFromValues()
        # boxSize = dimVals[-1]  # The final box size will be the box size specified for the last round
        # sRateDotBoxSize = sRate * boxSize / 2
        fscSet = self._createSetOfFSCs()
        fscFile = join(self.getLastIterAvgsDir(), 'eo_fsc_ref_001_ite_%04d.fsc' % nIters)

        with open(fscFile, 'r') as file:
            contents = file.read()
            fscValues = [float(val) for val in contents.split()]
            nyquistFreq = 1 / (2 * sRate)
            # nPoints = boxSize / 2 # + 1  # Freq. points + 1 (Because of Fourier's symmetry)
            nPoints = len(fscValues)
            step = nyquistFreq / (nPoints - 1)
            freqPoints = [step * i for i in range(1, nPoints + 1)]
            # invResolution = [sRateDotBoxSize / (n + 1) for n in range(round(boxSize/2))]

        fsc = FSC()
        fsc.setData(freqPoints, fscValues)
        fscSet.append(fsc)

        fscSet.write()
        return fscSet

    def closeSetsStep(self):
        for outputset in self._iterOutputsNew():
            if isinstance(outputset, SetOfSubTomograms):
                outputset[1].setStreamState(Set.STREAM_CLOSED)
        self._store()

    # --------------------------- UTILS functions --------------------------------
    def getTotalIterations(self):
        iters = self.numberOfIters.getListFromValues()
        return sum(iters)

    def showDynamoGUI(self):
        fhCommands2 = open(self._getExtraPath(SHOW_PROJECT_CMD_FILE), 'w')
        content2 = "dcp '%s';" % DYNAMO_ALIGNMENT_PROJECT
        fhCommands2.write(content2)
        fhCommands2.close()
        Plugin.runDynamo(self, SHOW_PROJECT_CMD_FILE, cwd=self._getExtraPath())

    def getDimRounds(self, nRounds):
        """The number of rounds will be determined the same as Dynamo, which is through the number of elements
        introduced in label 'Iterations'. The parameter 'Particle dimensions' present a specific behavior: if one round,
        a zero value will indicate that the size of the particles is the same as the size of the input subtomogrmas.
        But, if there are more than one rounds, the specific size considered for the particles at that round must be
        specified. This method manages this scenario to avoid the user be forced to introduce the dimensions everytime.
        """
        if nRounds == 1:
            if self.dim.get() != DEFAULT_DIM:
                return self.dim.get()
            else:
                dim, _, _ = self.inputVolumes.get().getDimensions()
                return dim
        else:
            dimVals = self.dim.getListFromValues()
            nDims = len(dimVals)
            if nRounds == nDims:
                return self.dim.get()
            elif nRounds > nDims:
                inParticleSize, _, _ = self.inputVolumes.get().getDimensions()
                dimPattern = str(inParticleSize) + ' '
                if nDims == 1 and dimVals[0] == 0:
                    return dimPattern * nRounds
                else:
                    return self.dim.get() + ' ' + dimPattern * (nRounds - nDims)

    def getRoundParams(self, dynamoParamName, param: String, projectName=DYNAMO_ALIGNMENT_PROJECT, caster=int):
        """ Returns the dynamo command for any of the params that can be specified in the rounds.
        See --> https://wiki.dynamo.biozentrum.unibas.ch/w/index.php/Starters_guide#Alignment_projects

        :param dynamoParamName: Dynamo's parameter name
        :param param: Scipion's param containing the values for the rounds
        :param projectName: Optional, defaults to DYNAMO_ALIGNMENT_PROJECT. Name of the dynamo alignment project

        :return the dvput commands as a string
        """
        # Get the values as list
        values = param.getListFromValues(caster=caster)
        command = ""
        for index, value in enumerate(values):
            finalParamName = dynamoParamName
            if index != 0:
                finalParamName += '_r' + str(index + 1)
            command += self.get_dvput(finalParamName, value, projectName=projectName)
        return command

    @staticmethod
    def get_dvput(paramName, value, projectName=DYNAMO_ALIGNMENT_PROJECT):
        """From Dynamo: Changes parameters of a project residing in disk.
        INPUT:
            project  : an existing project
            option   :  a string defining what to do with the modified project:
                       'disk','d'    :  save modified project
                       'unfold','u'  :  unfold modified project
                       'cd'          :  save only if passes check
                       'cu'          :  unfold only if passes check

            parameter/value couples:
                'inround' : integer that identifies a round. Restricts all the subsequent round parameter modifications
                            to one round.
                You can input any series of  parameter/value couples where the parameter is a legal Dynamo project
                parameters (type dynamo_vpr_help for a complete list).
        """
        return "dvput('%s', 'disk', '%s', '%s')\n" % (projectName, paramName, value)

    def get_computing_command(self):
        """ Returns the dynamo commands related to the angular search, threashold, GPu, ..."""
        command = self.getRoundParams("dim", self.dimRounds)
        command += self.get_dvput("apix", self.inputVolumes.get().getSamplingRate())

        symType = self.sym
        if symType.get() =='I' or symType.get() =='i':
            symType = String('icos')
        command += self.getRoundParams('sym', symType, caster=str)
        command += self.getRoundParams("ite", self.numberOfIters)
        # command += self.get_dvput('mra', int(self.doMra))
        # command += self.get_dvput('pcas', int(self.pca.get()))
        # --- Angular scanning ---
        command += self.getRoundParams("cr", self.cr)
        command += self.getRoundParams("cs", self.cs)
        command += self.getRoundParams("cf", self.cf)
        # command += self.get_dvput('ccp', self.ccp)
        command += self.getRoundParams('rf', self.rf)
        command += self.getRoundParams('rff', self.rff)
        command += self.getRoundParams("ir", self.inplane_range)
        command += self.getRoundParams("is", self.inplane_sampling)
        command += self.getRoundParams("if", self.inplane_flip)
        # command += self.get_dvput('icp', self.inplane_check_peak)
        # --- Thresholding ---
        command += self.get_dvput('stm', self.separation)
        if not self.anyValActiveInNumListParam(self.thresholdMode) \
                and not self.anyValActiveInNumListParam(self.thresholdMode2) \
                and not self.anyValActiveInNumListParam(self.limm):
            # Don't compute the CC matrix
            command += self.get_dvput('ccms', 0)
        else:
            # CC matrix stuff
            command += self.get_dvput('ccms', 1)
            command += self.get_dvput('ccmt', 'align')
            command += self.get_dvput('batch', self.ccmatrixBatch)
            # Thresholding stuff
            command += self.getRoundParams('thrm', self.thresholdMode)
            command += self.getRoundParams('thr', self.threshold, caster=float)
            command += self.getRoundParams('thr2m', self.thresholdMode2)
            command += self.getRoundParams('thr2', self.threshold2, caster=float)
        # --- Area search ---
        command += self.getRoundParams('limm', self.limm)
        command += self.getRoundParams('lim', self.lim)
        # --- Filtering ---
        command += self.getRoundParams('low', self.low)
        command += self.getRoundParams('high', self.high)

        # --- Processing software + hardware resources ---
        command += self.get_dvput('mwa', self.binThreads.get())  # Cores used to calculate the average in each iter
        if self.useGpu.get():
            # Param 'cores' is used to specify the number of CPUs involved in the alignment. If GPU is used, Dynamo
            # only works well setting it to 1.
            command += self.get_dvput('cores', 1)  # Not working with more than 1 CPU when using GPU
            command += self.get_dvput('destination', 'standalone_gpu')
            command += self.get_dvput('gpu_motor', 'spp')
            # command += self.get_dvput('gpu_identifier_set', self.getGpuList()[0])
        else:
            command += self.get_dvput('cores', self.binThreads.get())
            command += self.get_dvput('destination', 'standalone')

        return command

    def _updateItem(self, item, row):
        row = self.getDynRow(item.getObjId())
        if row is None:
            # This is to consider possible particle removal carried out by Dynamo during the alignment
            item._appendItem = False
        else:
            # row to subtomo
            dynTableLine2Subtomo(row, item)

    def prepareMask(self, maskObj):
        if maskObj:
            if isinstance(maskObj, SetOfVolumes):
                writeSetOfVolumes(maskObj, join(self._getExtraPath(), 'fmasks/fmask_initial_ref_'), 'ix')
                return self.get_dvput('fmask', self.masksDir)
            else:
                return self.get_dvput('fmask', abspath(maskObj.getFileName()))
        else:
            return ''

    def getLastIterResultsDir(self):
        return self._getExtraPath('%s', 'results', 'ite_%04d') % \
               (DYNAMO_ALIGNMENT_PROJECT, self.getTotalIterations())

    def getLastIterAvgsDir(self):
        return join(self.getLastIterResultsDir(), 'averages')

    def sizesOk(self, inVolume, checkLE=True):
        """Method to check the size conditions from Dynamo:
        - The size of the template should be lower or equal than the size of the particles.
        - The size of the masks must be equal to the size of the template."""
        refDims = self.templateRef.get().getDimensions()
        testDims = inVolume.getDimensions()
        if checkLE:
            return testDims <= refDims
        else:
            return testDims == refDims

    def samplingOk(self):
        samplingRef = self.templateRef.get().getSamplingRate()
        samplingSubtomos = self.inputVolumes.get().getSamplingRate()
        checkResult = False
        tol = 0.005
        if abs(samplingRef-samplingSubtomos) > tol:
            return False
        else:
            return True

    @staticmethod
    def anyValActiveInNumListParam(iParam) -> bool:
        """Checks if any of the values of a NumericListParam is greater than 0, which means to
        be active at least in one of the rounds"""
        return np.any(np.array(iParam.getListFromValues()) > 0)

    def getResultsTblFile(self):
        niters = self.getTotalIterations()
        return join(self.getLastIterAvgsDir(), 'refined_table_ref_001_ite_%04d.tbl' % niters)

    def getDynRow(self, lineId):
        if self.dynTableDict is None:
            self._loadDynamoTable()
        return self.dynTableDict.get(lineId, None)

    def _loadDynamoTable(self):
        """Reads a Dynamo tbl file and stores it in a dictionary of type:
        {key = objId (first number in a Dynamo table row), value = line}"""
        tblFile = self.getResultsTblFile()
        with open(tblFile, 'r') as dynTable:
            self.dynTableDict = {}
            for lineNum, line in enumerate(dynTable):
                self.dynTableDict[int(line.split()[0])] = line

    # --------------------------- INFO functions --------------------------------
    def _validate(self):
        validateMsgs = []
        # doMra = isinstance(self.templateRef.get(), SetOfVolumes)
        # ref = self.templateRef.get()
        subtomo = self.inputVolumes.get().getFirstItem()
        masks = [self.alignMask.get(), self.fmask.get(), self.smask.get()]  # self.cmask.get()
        introducedMasks = any(masks)
        # if doMra:
        #
        #     def getVolumesSetSize(iVol):
        #         return 1 if isinstance(iVol, Volume) else iVol.getSize()
        #
        #     refSize = getVolumesSetSize(ref)
        #     masksSetSizes = [getVolumesSetSize(mask) for mask in masks if mask]
        #     if introducedMasks:
        #         if any(masksSetSizes) != refSize:
        #             validateMsgs.append('All the optional introduced masks must be sets of volumes of the same '
        #                                 'size as the set of references')

        # Check the reference
        if not self.sizesOk(subtomo, False):
            validateMsgs.append('The size of the template should be equal to the size of the particles.')
        # Check sampling rate reference and subtomograms
        if not self.samplingOk():
            validateMsgs.append('The sampling of the subtomograms does not match with the sampling of the subtomograms.'
                                'Please resample any of them')
        # Check the masks
        if introducedMasks:
            for mask in masks:
                if mask:
                    if not self.sizesOk(mask, False):
                        validateMsgs.append('The introduced masks must be of the same size as the template.')
                        break
        # Check the dims values
        dimValues = self.dim.getListFromValues()
        nDims = len(dimValues)
        nIters = len(self.numberOfIters.getListFromValues())
        if nIters > 1 and nDims > 1 and np.any(np.array(dimValues) == 0):
            validateMsgs.append('If working with multiple rounds, the *particle dimensions* for each round must be '
                                'greater than 0.')
        # Check the flip modes
        coneFlipModes = self.cf.getListFromValues()
        aziFlipModes = self.inplane_flip.getListFromValues()
        for roundVal in coneFlipModes + aziFlipModes:
            if roundVal not in FLIP_MODES:
                validateMsgs.append('Non-valid value detected for one of the *cone flip*. Please check the help to '
                                    'see the admitted values.')

        # Check the thresholds modes values
        th1Modes = self.thresholdMode.getListFromValues()
        th2Modes = self.thresholdMode2.getListFromValues()
        areaSearchValues = self.limm.getListFromValues()
        for roundVal in th1Modes + th2Modes:
            if roundVal not in AVG_THRESHOLD_MODES:
                validateMsgs.append('Non-valid value detected for one of the *thresholds*. Please check the help to '
                                    'see the admitted values.')
                break
        for roundVal in areaSearchValues:
            if roundVal not in AREA_SEARCH_MODES:
                validateMsgs.append('Non-valid value detected for the *area search mode*. Please check the help to see '
                                    'the admitted values.')
                break
        return validateMsgs

    def _warnings(self):
        msg = []
        nelems = len(self.inputVolumes.get())
        if nelems>1000:
            msg.append('The number of subtomograms is large, this amount of '
                       'data could not fit in the GPU, and therefore dynamo can fail.')
        return msg

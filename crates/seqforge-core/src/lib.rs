// seqforge-core: data model + typed command surface, no GUI deps.
//
//  - `document`  — legacy Document/Feature types still used by the
//                   BioOps::load adapter (`seqforge-bio` returns
//                   `Document`; the app shells it into a Buffer +
//                   Annotations).
//  - `model`     — editor-ready types: Buffer, Annotations, View,
//                   ViewKind plus id newtypes. The canonical state
//                   shape after Stage 2.5a.
//  - `commands`  — ViewerRequest, ViewerResponse,
//                   dispatch(), DispatchError.

pub mod commands;
pub mod document;
pub mod fragment;
pub mod history;
pub mod model;
pub mod mutations;
pub mod recipe;
pub mod span;
pub mod topology;
pub mod transport;

pub use commands::{
    ReformatIsotypeInfo, ReformatRegionInfo, KeybindingInfo, AminoAcidCount, AssemblyBinPreview, LiabilityInfo, LiabilityRuleInfo, MotifInfo, MotifRuleInfo, RegionInfo, RegionRuleInfo, CdrInfo, CdrDomainInfo, BlastHitInfo, RecordMatchInfo,ConstantReferenceInfo, EngineeringSetInfo, FcCategoryRow, FcMutationRow, FcPatternRow, MutationInfo, MutationSummary, NumberedResidueInfo, NumberingStretchInfo, AssemblyComboPreview, AssemblyPartPreview, BioOps, CodonTableInfo,
    CommonFeatureInfo, CommonPrimerInfo, ConfigEntry, DetectedFeature, DetectedPrimer,
    DispatchError, DocInfo, EnzymeCountInfo, EnzymeListInfo, EnzymeOp, FeatureKindInfo,
    FidelityMatrixPreview, OrfInfo, PrimerInfo, ProteinPropsInfo, PrimerSiteInfo, PrimerState, ProductInfo,
    SiteChangeInfo, Target, TargetKind, ThemeInfo, UnresolvedSiteInfo, ViewerRequest,
    AssemblyJunctionInfo, AssemblyPartInfo, AssemblyProductInfo, BatchSiteDocInfo, GraftAcceptorInfo, GraftCdrInfo, GraftLibraryInfo, GraftLibrarySpec, GraftVernierInfo, TraceAlignmentInfo, TraceProblemInfo, TraceReadInfo, DesignedFragmentInfo, DesignedPrimerInfo, PrimerSetInfo, ReverseDocInfo,
    ViewerResponse, dispatch, hit_position, invert_selection, next_hit, rescan_if_stale,
};
pub use document::{
    COLOR_FWD_QUALIFIER, COLOR_REV_QUALIFIER, CutSite, Document, Feature, FeatureId, Lineage,
    LineageOp, Location, MethylContext, MethylState, Molecule, Primer, PrimerId, SearchHit, Strand,
    Topology, format_rgb_hex, parse_rgb_hex,
};
pub use fragment::{End, Fragment, OverhangSide, Product};
pub use history::{EditKind, History, HistoryEntry};
pub use model::{
    AlignId, AlignSelection, Annotations, Buffer, BufferId, CutSiteKey, DeleteIntent, RecipeId, Selection, View,
    ViewId, ViewKind, ViewSelection,
};
pub use recipe::{
    Bin, Boundary, Expand, FeatureSide, JoinKind, PrepareKind, Recipe, Source, SourceRef, SpanEnds,
    TopologyIntent, default_role,
};
pub use span::{Pieces, Span};
pub use topology::{reverse_complement_circular, rotate_origin};
pub use transport::{
    Orient, PartialPolicy, SeqSlice, extract, place, reverse_complement_annotations,
};

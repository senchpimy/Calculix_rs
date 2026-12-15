//! Keyword classification and keyword-parameter handling.

use crate::lexer::normalize_name;

/// Keywords understood by the parser. Unknown keywords are skipped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Keyword {
    Heading,
    Node,
    Nset,
    Element,
    Elset,
    Material,
    Elastic,
    Density,
    Expansion,
    Conductivity,
    SpecificHeat,
    Plastic,
    MohrCoulomb,
    MohrCoulombHardening,
    Hyperelastic,
    Creep,
    RateDependent,
    DamageInitiation,
    DamageEvolution,
    Damping,
    CyclicHardening,
    UserMaterial,
    SolidSection,
    ShellSection,
    Membrane,
    BeamSection,
    FluidSection,
    UserSection,
    Spring,
    Mass,
    Orientation,
    Distribution,
    Amplitude,
    Transform,
    TransformF,
    Coupling,
    Kinematic,
    Distributing,
    RigidBody,
    ContactPair,
    Tie,
    Adjust,
    SurfaceInteraction,
    SurfaceBehavior,
    Friction,
    ContactDamping,
    GapConductance,
    GapHeatGeneration,
    Gap,
    DistributingCoupling,
    PretensionSection,
    ChangeMaterial,
    ChangeSolidSection,
    ChangePlastic,
    ChangeFriction,
    ChangeSurfaceBehavior,
    ChangeContactType,
    ModelChange,
    Mpc,
    NetworkMpc,
    UserElement,
    NodalThickness,
    Normal,
    Field,
    SectionControls,
    Controls,
    Surface,
    Boundary,
    Cload,
    Dload,
    Dsload,
    Equation,
    InitialConditions,
    PhysicalConstants,
    Temperature,
    Dflux,
    Cflux,
    Film,
    Radiate,
    Step,
    Static,
    Dynamic,
    Frequency,
    ComplexFrequency,
    SelectCyclicSymmetryModes,
    Buckle,
    HeatTransfer,
    CoupledTemperatureDisplacement,
    Visco,
    ModalDamping,
    NoAnalysis,
    Output,
    Restart,
    Substructure,
    NodePrint,
    ElPrint,
    NodeFile,
    ElFile,
    ContactFile,
    ContactPrint,
    SectionPrint,
    EndStep,
    Unknown,
}

impl Keyword {
    /// Classify a keyword name. The name is expected to be already normalised
    /// (upper case, whitespace removed), but this method normalises again so
    /// it is safe to call with raw text.
    pub fn parse(name: &str) -> Keyword {
        match normalize_name(name).as_str() {
            "HEADING" => Keyword::Heading,
            "NODE" => Keyword::Node,
            "NSET" => Keyword::Nset,
            "ELEMENT" => Keyword::Element,
            "ELSET" => Keyword::Elset,
            "MATERIAL" => Keyword::Material,
            "ELASTIC" => Keyword::Elastic,
            "DENSITY" => Keyword::Density,
            "EXPANSION" => Keyword::Expansion,
            "CONDUCTIVITY" => Keyword::Conductivity,
            "SPECIFICHEAT" => Keyword::SpecificHeat,
            "PLASTIC" => Keyword::Plastic,
            "MOHRCOULOMB" => Keyword::MohrCoulomb,
            "MOHRCOULOMBHARDENING" => Keyword::MohrCoulombHardening,
            "HYPERELASTIC" => Keyword::Hyperelastic,
            "CREEP" => Keyword::Creep,
            "RATEDEPENDENT" => Keyword::RateDependent,
            "DAMAGEINITIATION" => Keyword::DamageInitiation,
            "DAMAGEEVOLUTION" => Keyword::DamageEvolution,
            "DAMPING" => Keyword::Damping,
            "CYCLICHARDENING" => Keyword::CyclicHardening,
            "USERMATERIAL" => Keyword::UserMaterial,
            "SOLIDSECTION" => Keyword::SolidSection,
            "SHELLSECTION" => Keyword::ShellSection,
            // Both `*MEMBRANE` (older decks) and `*MEMBRANE SECTION` occur.
            "MEMBRANE" | "MEMBRANESECTION" => Keyword::Membrane,
            "BEAMSECTION" => Keyword::BeamSection,
            // `*FLUID SECTION` and the plural `*FLUID SECTIONS` spelling used
            // by several decks (`gaspipe-fanno9`, `massflow_percent_ccx`).
            // `../src/calinput.f` matches only the first 13 characters
            // (`*FLUIDSECTION`), which accepts the plural as well.
            "FLUIDSECTION" | "FLUIDSECTIONS" => Keyword::FluidSection,
            "USERSECTION" => Keyword::UserSection,
            "SPRING" => Keyword::Spring,
            "MASS" => Keyword::Mass,
            "ORIENTATION" => Keyword::Orientation,
            "DISTRIBUTION" => Keyword::Distribution,
            "AMPLITUDE" => Keyword::Amplitude,
            "TRANSFORM" => Keyword::Transform,
            "TRANSFORMF" => Keyword::TransformF,
            "COUPLING" => Keyword::Coupling,
            "KINEMATIC" | "CKINEMATIC" => Keyword::Kinematic,
            "DISTRIBUTING" => Keyword::Distributing,
            "RIGIDBODY" => Keyword::RigidBody,
            "CONTACTPAIR" => Keyword::ContactPair,
            "TIE" => Keyword::Tie,
            "ADJUST" => Keyword::Adjust,
            "SURFACEINTERACTION" => Keyword::SurfaceInteraction,
            "SURFACEBEHAVIOR" => Keyword::SurfaceBehavior,
            "FRICTION" => Keyword::Friction,
            "CONTACTDAMPING" => Keyword::ContactDamping,
            "GAPCONDUCTANCE" => Keyword::GapConductance,
            "GAPHEATGENERATION" => Keyword::GapHeatGeneration,
            "GAP" => Keyword::Gap,
            "DISTRIBUTINGCOUPLING" => Keyword::DistributingCoupling,
            "PRE-TENSIONSECTION" => Keyword::PretensionSection,
            "CHANGEMATERIAL" => Keyword::ChangeMaterial,
            "CHANGESOLIDSECTION" => Keyword::ChangeSolidSection,
            "CHANGEPLASTIC" => Keyword::ChangePlastic,
            "CHANGEFRICTION" => Keyword::ChangeFriction,
            "CHANGESURFACEBEHAVIOR" => Keyword::ChangeSurfaceBehavior,
            "CHANGECONTACTTYPE" => Keyword::ChangeContactType,
            "MODELCHANGE" => Keyword::ModelChange,
            "MPC" => Keyword::Mpc,
            "NETWORKMPC" => Keyword::NetworkMpc,
            "USERELEMENT" => Keyword::UserElement,
            "NODALTHICKNESS" => Keyword::NodalThickness,
            "NORMAL" => Keyword::Normal,
            "FIELD" => Keyword::Field,
            "SECTIONCONTROLS" => Keyword::SectionControls,
            "CONTROLS" => Keyword::Controls,
            "SURFACE" => Keyword::Surface,
            "BOUNDARY" => Keyword::Boundary,
            "CLOAD" => Keyword::Cload,
            "DLOAD" => Keyword::Dload,
            "DSLOAD" => Keyword::Dsload,
            "EQUATION" => Keyword::Equation,
            "INITIALCONDITIONS" => Keyword::InitialConditions,
            "PHYSICALCONSTANTS" => Keyword::PhysicalConstants,
            "TEMPERATURE" => Keyword::Temperature,
            "DFLUX" => Keyword::Dflux,
            "CFLUX" => Keyword::Cflux,
            "FILM" => Keyword::Film,
            "RADIATE" => Keyword::Radiate,
            "STEP" => Keyword::Step,
            "STATIC" => Keyword::Static,
            "DYNAMIC" => Keyword::Dynamic,
            "FREQUENCY" => Keyword::Frequency,
            "COMPLEXFREQUENCY" => Keyword::ComplexFrequency,
            "SELECTCYCLICSYMMETRYMODES" => Keyword::SelectCyclicSymmetryModes,
            "BUCKLE" => Keyword::Buckle,
            "HEATTRANSFER" => Keyword::HeatTransfer,
            "COUPLEDTEMPERATURE-DISPLACEMENT" => Keyword::CoupledTemperatureDisplacement,
            "VISCO" => Keyword::Visco,
            "MODALDAMPING" => Keyword::ModalDamping,
            "NOANALYSIS" => Keyword::NoAnalysis,
            "OUTPUT" => Keyword::Output,
            "RESTART" => Keyword::Restart,
            "SUBSTRUCTURE" | "SUBSTRUCTUREGENERATE" => Keyword::Substructure,
            "NODEPRINT" => Keyword::NodePrint,
            "ELPRINT" => Keyword::ElPrint,
            "NODEFILE" => Keyword::NodeFile,
            "ELFILE" => Keyword::ElFile,
            "CONTACTFILE" => Keyword::ContactFile,
            "CONTACTPRINT" => Keyword::ContactPrint,
            "SECTIONPRINT" => Keyword::SectionPrint,
            "ENDSTEP" => Keyword::EndStep,
            _ => Keyword::Unknown,
        }
    }
}

/// The parameters of a keyword line (`*KEYWORD, A=1, B=2, FLAG`).
#[derive(Debug, Clone, Default)]
pub struct Params {
    entries: Vec<(String, String)>,
}

impl Params {
    /// Parse the text following the first comma of a keyword line.
    pub fn parse(text: Option<&str>) -> Self {
        let mut entries = Vec::new();
        if let Some(text) = text {
            for field in text.split(',') {
                let field = field.trim();
                if field.is_empty() {
                    continue;
                }
                match field.split_once('=') {
                    Some((key, value)) => entries.push((
                        normalize_name(key),
                        value.trim().trim_matches('"').to_string(),
                    )),
                    None => entries.push((normalize_name(field), String::new())),
                }
            }
        }
        Self { entries }
    }

    /// Value of a parameter (case/whitespace insensitive key), last one wins.
    pub fn get(&self, key: &str) -> Option<&str> {
        let key = normalize_name(key);
        self.entries
            .iter()
            .rev()
            .find(|(k, _)| *k == key)
            .map(|(_, v)| v.as_str())
    }

    /// True when the parameter is present, with or without a value.
    pub fn has(&self, key: &str) -> bool {
        self.get(key).is_some()
    }

    /// True when the parameter is present and its value is `YES` (or when the
    /// flag is present without a value).
    pub fn flag(&self, key: &str) -> bool {
        match self.get(key) {
            Some(v) => v.is_empty() || v.eq_ignore_ascii_case("YES"),
            None => false,
        }
    }

    /// True when the parameter equals `value` (case insensitive).
    pub fn is(&self, key: &str, value: &str) -> bool {
        self.get(key)
            .is_some_and(|v| normalize_name(v) == normalize_name(value))
    }

    /// All parameter keys (normalised, in deck order, duplicates included).
    pub fn keys(&self) -> impl Iterator<Item = &str> {
        self.entries.iter().map(|(k, _)| k.as_str())
    }

    /// All `(key, value)` pairs in deck order.
    pub fn entries(&self) -> impl Iterator<Item = (&str, &str)> {
        self.entries.iter().map(|(k, v)| (k.as_str(), v.as_str()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keywords_are_case_and_space_insensitive() {
        assert_eq!(Keyword::parse("solid section"), Keyword::SolidSection);
        assert_eq!(Keyword::parse("SOLIDSECTION"), Keyword::SolidSection);
        assert_eq!(Keyword::parse("End Step"), Keyword::EndStep);
        assert_eq!(Keyword::parse("node file"), Keyword::NodeFile);
        assert_eq!(Keyword::parse("plastic"), Keyword::Plastic);
        assert_eq!(Keyword::parse("beam section"), Keyword::BeamSection);
        assert_eq!(Keyword::parse("fluid section"), Keyword::FluidSection);
        assert_eq!(Keyword::parse("fluid sections"), Keyword::FluidSection);
        assert_eq!(Keyword::parse("model change"), Keyword::ModelChange);
        assert_eq!(Keyword::parse("change friction"), Keyword::ChangeFriction);
        assert_eq!(Keyword::parse("transformf"), Keyword::TransformF);
        assert_eq!(Keyword::parse("mpc"), Keyword::Mpc);
        assert_eq!(Keyword::parse("normal"), Keyword::Normal);
        assert_eq!(Keyword::parse("controls"), Keyword::Controls);
        assert_eq!(Keyword::parse("contact damping"), Keyword::ContactDamping);
        assert_eq!(Keyword::parse("contact pair"), Keyword::ContactPair);
        assert_eq!(
            Keyword::parse("coupled temperature-displacement"),
            Keyword::CoupledTemperatureDisplacement
        );
    }

    #[test]
    fn parses_parameters_and_flags() {
        let p = Params::parse(Some(" TYPE=C3D20 , ELSET=Eall, GENERATE,OP=new"));
        assert_eq!(p.get("type"), Some("C3D20"));
        assert_eq!(p.get("ELSET"), Some("Eall"));
        assert!(p.has("GENERATE"));
        assert!(p.flag("GENERATE"));
        assert!(p.is("op", "new"));
        assert_eq!(p.get("missing"), None);
    }
}

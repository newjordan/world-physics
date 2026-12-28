//! Regional rock classes and legacy lode identifiers retained for seed compatibility.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Province {
    Karst,
    Ironroot,
    CoalMeasures,
    Rift,
    SaltBasin,
    CrystalMassif,
    Granite,
}

pub const PROVINCES: [Province; 7] = [
    Province::Karst,
    Province::Ironroot,
    Province::CoalMeasures,
    Province::Rift,
    Province::SaltBasin,
    Province::CrystalMassif,
    Province::Granite,
];

impl Province {
    pub fn short(self) -> &'static str {
        match self {
            Province::Karst => "KARST",
            Province::Ironroot => "IRONROOT",
            Province::CoalMeasures => "COAL",
            Province::Rift => "RIFT",
            Province::SaltBasin => "SALT",
            Province::CrystalMassif => "CRYSTAL",
            Province::Granite => "GRANITE",
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Province::Karst => "Karst",
            Province::Ironroot => "Ironroot Hills",
            Province::CoalMeasures => "Coal Measures",
            Province::Rift => "The Rift",
            Province::SaltBasin => "Salt Basin",
            Province::CrystalMassif => "Crystal Massif",
            Province::Granite => "Granite Shield",
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Critical {
    Mithril,
    Adamant,
    Starmetal,
    Deepglass,
    Sunstone,
}

pub const CRITICALS: [Critical; 5] = [
    Critical::Mithril,
    Critical::Adamant,
    Critical::Starmetal,
    Critical::Deepglass,
    Critical::Sunstone,
];

impl Critical {
    pub fn id(self) -> &'static str {
        match self {
            Critical::Mithril => "mithril",
            Critical::Adamant => "adamant",
            Critical::Starmetal => "starmetal",
            Critical::Deepglass => "deepglass",
            Critical::Sunstone => "sunstone",
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Critical::Mithril => "Mithril",
            Critical::Adamant => "Adamant",
            Critical::Starmetal => "Starmetal",
            Critical::Deepglass => "Deepglass",
            Critical::Sunstone => "Sunstone",
        }
    }

    pub fn from_depth(self) -> u16 {
        match self {
            Critical::Starmetal => 6,
            Critical::Sunstone => 14,
            Critical::Mithril => 25,
            Critical::Deepglass => 45,
            Critical::Adamant => 75,
        }
    }
    pub fn from_id(id: &str) -> Option<Critical> {
        CRITICALS.into_iter().find(|c| c.id() == id)
    }
}

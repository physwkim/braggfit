//! A tree of NeXus groups as it is to stand in an HDF5 file.

use rust_hdf5::types::HBool;
use rust_hdf5::{H5Dataset, H5File, H5Group, H5Type, Hdf5Error, VarLenUnicode};

/// Smaller arrays would only grow by a compression.
const WORTH_COMPRESSING: usize = 64;
const LEVEL: u32 = 4;

#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Data {
    Text(String),
    Number(f64),
    Count(u64),
    Flag(bool),
    Texts(Vec<String>),
    /// NaN where there is none.
    Numbers(Vec<f64>),
    Counts(Vec<u64>),
    Flags(Vec<bool>),
    /// Row-major, with so many columns.
    Table(Vec<f64>, usize),
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Attribute {
    Text(String),
    Texts(Vec<String>),
}

impl From<&str> for Attribute {
    fn from(text: &str) -> Self {
        Self::Text(text.into())
    }
}

impl From<String> for Attribute {
    fn from(text: String) -> Self {
        Self::Text(text)
    }
}

impl From<Vec<String>> for Attribute {
    fn from(texts: Vec<String>) -> Self {
        Self::Texts(texts)
    }
}

#[derive(Debug)]
struct Field {
    name: String,
    data: Data,
    attributes: Vec<(&'static str, String)>,
}

#[derive(Debug)]
pub(crate) struct Group {
    name: String,
    attributes: Vec<(&'static str, Attribute)>,
    fields: Vec<Field>,
    groups: Vec<Group>,
}

impl Group {
    pub(crate) fn new(name: &str, class: &str) -> Self {
        Self {
            name: name.into(),
            attributes: vec![("NX_class", class.into())],
            fields: Vec::new(),
            groups: Vec::new(),
        }
    }

    pub(crate) fn name(&self) -> &str {
        &self.name
    }

    pub(crate) fn attribute(&mut self, name: &'static str, value: impl Into<Attribute>) {
        self.attributes.push((name, value.into()));
    }

    pub(crate) fn field(&mut self, name: &str, data: Data) {
        self.described(name, data, Vec::new());
    }

    pub(crate) fn with_units(&mut self, name: &str, data: Data, units: &str) {
        self.described(name, data, vec![("units", units.into())]);
    }

    pub(crate) fn described(
        &mut self,
        name: &str,
        data: Data,
        attributes: Vec<(&'static str, String)>,
    ) {
        self.fields.push(Field {
            name: name.into(),
            data,
            attributes,
        });
    }

    pub(crate) fn add(&mut self, group: Group) {
        self.groups.push(group);
    }

    /// The group `name` in this one, new if there is none.
    pub(crate) fn child(&mut self, name: &str, class: &str) -> &mut Group {
        let found = self.groups.iter().position(|group| group.name == name);
        let at = found.unwrap_or_else(|| {
            self.groups.push(Self::new(name, class));
            self.groups.len() - 1
        });
        &mut self.groups[at]
    }

    /// A number for one frame at `path` below this group, unless something is there already.
    pub(crate) fn put(&mut self, path: &str, value: f64, units: Option<&str>) {
        let taken = |group: &Self, name: &str| group.fields.iter().any(|own| own.name == name);
        match path.split_once('/') {
            Some((name, _)) if taken(self, name) => {}
            Some((name, rest)) => {
                let class = match name {
                    "sample" => "NXsample",
                    _ => "NXcollection",
                };
                self.child(name, class).put(rest, value, units);
            }
            None if taken(self, path) || self.groups.iter().any(|own| own.name == path) => {}
            None => {
                let units = units.map(|units| ("units", units.to_owned()));
                self.described(path, Data::Numbers(vec![value]), Vec::from_iter(units));
            }
        }
    }

    /// A name for something in this group that NeXus allows, unlike those before it.
    pub(crate) fn free_name(&self, wanted: &str) -> String {
        let taken = |name: &str| {
            self.groups.iter().any(|group| group.name == name)
                || self.fields.iter().any(|field| field.name == name)
        };
        let name = valid(wanted);
        if !taken(&name) {
            return name;
        }
        let mut others = (2..).map(|number| format!("{name}_{number}"));
        others.find(|name| !taken(name)).expect("endless")
    }

    pub(crate) fn write(&self, parent: &H5Group) -> Result<(), Hdf5Error> {
        let own = parent.create_group(&self.name)?;
        for (name, value) in &self.attributes {
            match value {
                Attribute::Text(text) => own.set_attr_string(name, text)?,
                Attribute::Texts(texts) => own.set_attr_string_array(name, &borrowed(texts))?,
            }
        }
        for field in &self.fields {
            let written = field.data.write(&own, &field.name)?;
            for (name, text) in &field.attributes {
                let attribute = written.new_attr::<VarLenUnicode>().shape(());
                attribute.create(name)?.write_string(text)?;
            }
        }
        self.groups.iter().try_for_each(|group| group.write(&own))
    }
}

/// The first of `groups` is the one to show.
pub(crate) fn write_root(file: &H5File, groups: &[Group]) -> Result<(), Hdf5Error> {
    file.set_attr_string("NX_class", "NXroot")?;
    if let Some(first) = groups.first() {
        file.set_attr_string("default", first.name())?;
    }
    let root = file.root_group();
    groups.iter().try_for_each(|group| group.write(&root))
}

fn borrowed(texts: &[String]) -> Vec<&str> {
    texts.iter().map(String::as_str).collect()
}

/// Letters, digits and underscores, which every version of NeXus allows.
pub(crate) fn valid(name: &str) -> String {
    let allowed = |c: char| if c.is_ascii_alphanumeric() { c } else { '_' };
    let name: String = name.chars().map(allowed).collect();
    match name.chars().next() {
        Some(first) if !first.is_ascii_digit() => name,
        _ => format!("_{name}"),
    }
}

impl Data {
    fn write(&self, group: &H5Group, name: &str) -> Result<H5Dataset, Hdf5Error> {
        match self {
            Self::Text(text) => group.write_vlen_strings_nd(name, &[text], &[]),
            Self::Texts(texts) => group.write_vlen_strings(name, &borrowed(texts)),
            Self::Number(value) => scalar(group, name, *value),
            Self::Count(value) => scalar(group, name, *value),
            Self::Flag(value) => scalar(group, name, HBool::from(*value)),
            Self::Numbers(values) => array(group, name, values, &[values.len()]),
            Self::Counts(values) => array(group, name, values, &[values.len()]),
            Self::Flags(values) => {
                let values: Vec<HBool> = values.iter().map(|value| (*value).into()).collect();
                array(group, name, &values, &[values.len()])
            }
            Self::Table(values, columns) => {
                let rows = values.len().checked_div(*columns).unwrap_or(0);
                array(group, name, values, &[rows, *columns])
            }
        }
    }
}

fn scalar<T: H5Type>(group: &H5Group, name: &str, value: T) -> Result<H5Dataset, Hdf5Error> {
    let made = group.new_dataset::<T>().scalar().create(name)?;
    made.write_raw(&[value])?;
    Ok(made)
}

/// In one chunk, compressed if there is enough of it.
pub(crate) fn array<T: H5Type>(
    group: &H5Group,
    name: &str,
    values: &[T],
    shape: &[usize],
) -> Result<H5Dataset, Hdf5Error> {
    let shape: Vec<u64> = shape.iter().map(|length| *length as u64).collect();
    let mut made = group.new_dataset::<T>().shape(&shape);
    if values.len() >= WORTH_COMPRESSING {
        made = made.chunk(&shape).shuffle_deflate(LEVEL);
    }
    let made = made.create(name)?;
    if !values.is_empty() {
        made.write_raw(values)?;
    }
    Ok(made)
}

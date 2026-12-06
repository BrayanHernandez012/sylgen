# Code Style Guide

## 1. General Principles

Code must prioritise:

- Readability.
- Consistency.
- Modularity.
- Maintainability.
- Clarity of implementation.

Unnecessary complexity should be avoided, favouring understandable and well-justified solutions.

## 2. Python Conventions

### 2.1. Imports

- All imports must be placed at the beginning of the file, after any module docstring or encoding declaration.
- Imports must be organised before executable code.
- Two blank lines must separate the import block from the rest of the code.
- Unnecessary or duplicate imports must be avoided.

### 2.2. Quotation Marks

- Use single quotation marks (`'`) for strings.
- Use double quotation marks when necessary to avoid unnecessary escape characters.

### 2.3. Indentation

- Use exactly four spaces per indentation level.
- Do not use tabs.

### 2.4. Assignments and Operators

- Do not leave spaces around the assignment operator when assigning simple literal values.

Examples:

```python
enabled=True
count=10
name='sequence'
```

- Maintain conventional spacing around operators in expressions.

```python
result = count + 10
```

### 2.5. Trailing Commas

- Add a trailing comma after the final element of any collection written across multiple lines, including lists, tuples, dictionaries and sets, where applicable.

```python
nucleotides=[
    'A',
    'T',
    'G',
    'C',
]
```

```python
sequence_data={
    'length': 2048,
    'gc_content': 45.7,
    'organism': 'Arabidopsis thaliana',
}
```

### 2.6. Spacing and Separation

- Leave one blank line between function and class definitions.
- Leave four blank lines before the main execution statement `if __name__ == '__main__':`.
- Maintain consistent visual separation between logical blocks of code.

### 2.7. Naming Conventions

- Use `snake_case` for variables and functions.
- Use `PascalCase` for classes.
- Use `UPPER_SNAKE_CASE` for constants.
- Use descriptive names that clearly represent the purpose of each element.

### 2.8. Code Documentation

- Use docstrings to document functions, classes and modules where appropriate.
- Clearly describe the purpose and behaviour of functions.
- Document parameters, return values and exceptions where necessary.

## 3. Bash Conventions

Bash contributions must maintain consistent and readable formatting, following the conventions established by existing scripts.

## 4. Consistency

Modifications must not introduce formatting conventions that conflict with those established by the project.

Code readability, consistency and maintainability take precedence over individual formatting preferences.
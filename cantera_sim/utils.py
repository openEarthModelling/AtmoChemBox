#!/usr/bin/env python3
# -*- coding: utf-8 -*-

def recursive_update(d, u):
    """Recursively update dict d with values from dict u."""
    for k, v in u.items():
        if isinstance(v, dict):
            d[k] = recursive_update(d.get(k, {}), v)
        else:
            d[k] = v
    return d

def validate_config(config, schema, path=""):
    """
    Recursively validate config dictionary against a schema.
    Schema structure: {key: type} or {key: {nested_schema}}
    """
    errors = []
    for key, expected_type in schema.items():
        curr_path = f"{path}.{key}" if path else key
        
        if key not in config:
            errors.append(f"Missing required field: {curr_path}")
            continue
            
        val = config[key]
        
        if isinstance(expected_type, dict):
            if not isinstance(val, dict):
                errors.append(f"Field {curr_path} must be a dictionary.")
            else:
                errors.extend(validate_config(val, expected_type, curr_path))
        elif isinstance(expected_type, (list, tuple)):
            # Allow multiple valid types, e.g. (int, float)
            if not isinstance(val, expected_type):
                errors.append(f"Field {curr_path} must be of type {expected_type}, got {type(val)}")
        else:
            if not isinstance(val, expected_type):
                errors.append(f"Field {curr_path} must be of type {expected_type}, got {type(val)}")
                
    return errors
